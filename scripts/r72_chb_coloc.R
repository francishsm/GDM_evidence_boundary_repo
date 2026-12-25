#!/usr/bin/env Rscript
# R72f: EAS(CHB) LD 敏感性 — 与全人群 LD 对照跑标准 coloc.abf
suppressPackageStartupMessages({library(coloc)})
base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"
genes <- c("NUDT5","MYO5C","KCNJ11","GLIS3","CDKAL1")
res <- data.frame()
for (g in genes) {
  ldf <- file.path(base, paste0("ld_chb_",g,".csv"))
  af  <- file.path(base, paste0("aligned4susie_",g,".tsv"))
  if (!file.exists(ldf)) { cat(g,": CHB LD missing, skip\n"); next }
  d <- read.delim(af); ld <- as.matrix(read.csv(ldf, row.names=1))
  keep <- intersect(d$snp, rownames(ld))
  d <- d[match(keep, d$snp),]; ld <- ld[keep, keep]
  n1 <- 79869; s1 <- 12024/n1; n2 <- median(d$eqtl_n, na.rm=TRUE)
  ds1 <- list(snp=d$snp, pvalues=pmax(d$gwas_p,1e-300), MAF=d$gwas_eaf, type="cc", N=n1, s=s1)
  ds2 <- list(snp=d$snp, pvalues=pmax(d$eqtl_p,1e-300), MAF=d$gwas_eaf, type="quant", N=n2)
  c0 <- coloc.abf(ds1, ds2, p1=1e-4, p2=1e-4, p12=1e-5)
  # 全人群 LD 对照
  ld_all <- as.matrix(read.csv(file.path(base,paste0("ld_",g,".csv")), row.names=1))
  ka <- intersect(d$snp, rownames(ld_all))
  da <- d[match(ka,d$snp),]; lda <- ld_all[ka,ka]
  ca <- coloc.abf(list(snp=da$snp,pvalues=pmax(da$gwas_p,1e-300),MAF=da$gwas_eaf,type="cc",N=n1,s=s1),
                  list(snp=da$snp,pvalues=pmax(da$eqtl_p,1e-300),MAF=da$gwas_eaf,type="quant",N=n2),
                  p1=1e-4,p2=1e-4,p12=1e-5)
  res <- rbind(res, data.frame(gene=g, n_chb=nrow(d), n_all=nrow(da),
    PP4_chb=as.numeric(c0$summary["PP.H4.abf"]), PP4_all=as.numeric(ca$summary["PP.H4.abf"]),
    diff=as.numeric(c0$summary["PP.H4.abf"])-as.numeric(ca$summary["PP.H4.abf"])))
  cat(g, "CHB", res$PP4_chb[nrow(res)], "ALL", res$PP4_all[nrow(res)], "\n")
}
write.csv(res, file.path(base,"r72_chb_coloc.csv"), row.names=FALSE)
print(res)
