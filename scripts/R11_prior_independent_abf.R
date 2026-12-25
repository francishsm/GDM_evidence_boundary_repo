# 第十一轮 R1：用真实 coloc 5.2.3 计算先验无关似然比 BF4/BF3 与完整 p12 敏感性曲线
suppressPackageStartupMessages(library(coloc))
base <- '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
genes <- c('GLIS3','SLC30A8','MTNR1B','CDKAL1','PCSK1','NUDT5','MYO5C')
p12s <- c(1e-4,1e-5,1e-6,1e-7)
lines <- list()
for (g in genes) {
  d <- read.table(file.path(base,paste0('R11_aligned_',g,'.tsv')),header=TRUE)
  gwas <- list(beta=d$beta_g, varbeta=d$var_g, MAF=pmin(d$eaf,1-d$eaf),
               type='cc', N=79869, s=12024/79869, snp=seq_len(nrow(d)))
  qtl  <- list(beta=d$beta_e, varbeta=d$var_e, MAF=pmin(d$eaf,1-d$eaf),
               type='quant', N=102, snp=seq_len(nrow(d)))
  r5 <- suppressWarnings(coloc.abf(gwas,qtl,p1=1e-4,p2=1e-4,p12=1e-5))
  labf <- r5$results
  # BF4/BF3 与 p12 完全无关：lse(lABF1+lABF2) - lse(lABF1) - lse(lABF2)
  lse <- function(x){ m<-max(x); m+log(sum(exp(x-m))) }
  log_bf43 <- lse(labf$lABF.df1 + labf$lABF.df2) - lse(labf$lABF.df1) - lse(labf$lABF.df2)
  bf43 <- exp(log_bf43)
  h4 <- sapply(p12s, function(p) as.numeric(suppressWarnings(coloc.abf(gwas,qtl,p1=1e-4,p2=1e-4,p12=p))$summary['PP.H4.abf']))
  names(h4) <- as.character(p12s)
  # 使 H4>=0.5 的最小 p12
  f <- function(p) as.numeric(suppressWarnings(coloc.abf(gwas,qtl,p1=1e-4,p2=1e-4,p12=p))$summary['PP.H4.abf'])-0.5
  p12star <- tryCatch(if (f(0.5)>0 && f(1e-9)<0) uniroot(f,c(1e-9,0.5),tol=1e-12)$root else NA, error=function(e) NA)
  cat(sprintf('%-9s BF4/BF3=%9.3f log10=%7.2f | H4(1e-5)=%.4f H4(1e-6)=%.4f H4(1e-7)=%.4f | p12*=%.2e\n',
              g, bf43, log10(bf43), h4['1e-05'], h4['1e-06'], h4['1e-07'], p12star))
  lines[[g]] <- list(n=nrow(d), BF4_BF3=bf43, log10_BF4_BF3=log10(bf43),
                     H4_by_p12=as.list(h4), min_p12_for_H4_05=p12star)
}
saveRDS(lines, file.path(base,'R11_prior_independent_abf.rds'))
