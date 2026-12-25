# 第十一轮：用真实 coloc 5.2.3 计算两个独立中国GDM GWAS的区域共定位
suppressPackageStartupMessages(library(coloc))
base <- '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
genes <- c('GLIS3','PAX4','SLC30A8','KCNJ11','MTNR1B','DGKB','CDKAL1','PCSK1','FOXA2','NUDT5','MYO5C')
out <- list()
for (g in genes) {
  f <- file.path(base, paste0('R11_gwascolloc_', g, '.tsv'))
  if (!file.exists(f)) next
  d <- read.table(f, header=TRUE)
  g1 <- list(beta=d$beta1, varbeta=d$var1, MAF=pmin(d$eaf,1-d$eaf),
             type='cc', N=79869, s=12024/79869, snp=seq_len(nrow(d)))
  g2 <- list(beta=d$beta2, varbeta=d$var2, MAF=pmin(d$eaf,1-d$eaf),
             type='cc', N=77566, s=11670/77566, snp=seq_len(nrow(d)))
  a5 <- suppressWarnings(coloc.abf(g1,g2,p1=1e-4,p2=1e-4,p12=1e-5))
  a6 <- suppressWarnings(coloc.abf(g1,g2,p1=1e-4,p2=1e-4,p12=1e-6))
  # leader SNP PP.H4
  top <- which.max(a5$results$SNP.PP.H4)
  out[[g]] <- list(n=nrow(d), H4_p12e5=as.numeric(a5$summary['PP.H4.abf']),
                   H4_p12e6=as.numeric(a6$summary['PP.H4.abf']),
                   H3_p12e5=as.numeric(a5$summary['PP.H3.abf']),
                   max_SNP_PP_H4=max(a5$results$SNP.PP.H4))
  cat(sprintf('%-9s n=%4d H3(1e-5)=%.4f H4(1e-5)=%.4f H4(1e-6)=%.4f maxSNP.H4=%.4f\n',
              g, nrow(d), out[[g]]$H3_p12e5, out[[g]]$H4_p12e5, out[[g]]$H4_p12e6, out[[g]]$max_SNP_PP_H4))
}
saveRDS(out, file.path(base,'R11_gwascolloc.rds'))
