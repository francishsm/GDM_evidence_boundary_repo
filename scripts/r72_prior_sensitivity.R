#!/usr/bin/env Rscript
# R72b: coloc 先验敏感性 — p1/p2/p12 网格, 标准 coloc.abf (P-mode, sign-blind)
suppressPackageStartupMessages({library(coloc)})
base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"
genes <- c("NUDT5","MYO5C","KCNJ11","GLIS3","CDKAL1")
grids <- expand.grid(p1=c(1e-5,1e-4,1e-3), p2=c(1e-5,1e-4,1e-3), p12=c(1e-6,1e-5,1e-4))
out <- data.frame()
for (g in genes) {
  af <- file.path(base, paste0("aligned4susie_",g,".tsv"))
  if (!file.exists(af)) next
  d <- read.delim(af)
  n1 <- 79869; s1 <- 12024/n1; n2 <- median(d$eqtl_n, na.rm=TRUE)
  ds1 <- list(snp=d$snp, pvalues=pmax(d$gwas_p,1e-300), MAF=d$gwas_eaf, type="cc", N=n1, s=s1)
  ds2 <- list(snp=d$snp, pvalues=pmax(d$eqtl_p,1e-300), MAF=d$gwas_eaf, type="quant", N=n2)
  for (i in seq_len(nrow(grids))) {
    c0 <- coloc.abf(ds1, ds2, p1=grids$p1[i], p2=grids$p2[i], p12=grids$p12[i])
    out <- rbind(out, data.frame(gene=g, p1=grids$p1[i], p2=grids$p2[i], p12=grids$p12[i],
      PP0=as.numeric(c0$summary["PP.H0.abf"]), PP1=as.numeric(c0$summary["PP.H1.abf"]),
      PP2=as.numeric(c0$summary["PP.H2.abf"]), PP3=as.numeric(c0$summary["PP.H3.abf"]),
      PP4=as.numeric(c0$summary["PP.H4.abf"])))
  }
  cat(g, "done\n")
}
write.csv(out, file.path(base,"r72_prior_sensitivity.csv"), row.names=FALSE)
# 决策稳健性汇总: 在所有先验组合下 PP4>0.8 的比例
stab <- do.call(rbind, lapply(split(out, out$gene), function(o)
  data.frame(gene=o$gene[1], n_grid=nrow(o), n_PP4_gt08=sum(o$PP4>0.8),
             PP4_min=min(o$PP4), PP4_max=max(o$PP4),
             PP4_range_pp=round(max(o$PP4)-min(o$PP4),4),
             decision_stable=(sum(o$PP4>0.8) %in% c(0,nrow(o))))))
write.csv(stab, file.path(base,"r72_prior_stability.csv"), row.names=FALSE)
print(stab)
