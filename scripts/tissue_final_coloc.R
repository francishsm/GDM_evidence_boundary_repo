suppressPackageStartupMessages(library(coloc))
base <- "tissue_aligned"
datasets <- c("FUSION_adipose","GTEx10_pancreas","GTEx10_adipose_sub")
genes <- c("GLIS3","KCNJ11","CDKAL1","NUDT5","MYO5C")
res <- data.frame()
for (ds in datasets) {
  for (g in genes) {
    f <- file.path(base, ds, paste0(g, ".tsv"))
    if (!file.exists(f)) next
    d <- read.delim(f, stringsAsFactors = FALSE)
    if (nrow(d) < 20) next
    pv1 <- d$gwas_p; pv1 <- pmax(pv1, 1e-300)
    pv2 <- d$qtl_p;  pv2 <- pmax(pv2, 1e-300)
    maf <- d$gwas_eaf
    ds1 <- list(snp=d$snp, pvalues=pv1, MAF=maf, type="cc", N=79869, s=12024/79869)
    ds2 <- list(snp=d$snp, pvalues=pv2, MAF=maf, type="quant", N=median(d$qtl_n, na.rm=TRUE))
    out <- tryCatch(coloc.abf(ds1, ds2, p1=1e-4, p2=1e-4, p12=1e-5), error=function(e) NULL)
    if (is.null(out)) next
    sm <- out$summary
    # p12 敏感性
    out2 <- tryCatch(coloc.abf(ds1, ds2, p1=1e-4, p2=1e-4, p12=1e-6), error=function(e) NULL)
    h4s <- if (is.null(out2)) NA else out2$summary["PP.H4.abf"]
    res <- rbind(res, data.frame(
      dataset=ds, gene=g, n_snp=nrow(d), n_qtl_n=median(d$qtl_n, na.rm=TRUE),
      H1=sm["PP.H1.abf"], H2=sm["PP.H2.abf"], H3=sm["PP.H3.abf"], H4=sm["PP.H4.abf"],
      H4_p12e6=h4s, row.names=NULL))
  }
}
write.csv(res, "tissue_coloc_results.csv", row.names=FALSE)
print(res)
