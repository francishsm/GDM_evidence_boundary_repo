suppressPackageStartupMessages(library(coloc))
genes <- c("GLIS3","KCNJ11","CDKAL1","NUDT5","MYO5C")
res <- data.frame()
for (gene in genes) {
  d <- read.delim(paste0("aligned/",gene,".tsv"), stringsAsFactors=FALSE)
  if (nrow(d) < 10) { cat(gene,": <10 SNPs, skip\n"); next }
  pv1 <- pmax(pmin(d$gwas_p, 1-1e-12), 1e-300)
  pv2 <- pmax(pmin(d$eqtl_p, 1-1e-12), 1e-300)
  maf <- pmin(d$gwas_eaf, 1-d$gwas_eaf)
  ok <- maf>0.001 & maf<0.999 & !is.na(pv1) & !is.na(pv2)
  d<-d[ok,]; pv1<-pv1[ok]; pv2<-pv2[ok]; maf<-maf[ok]
  ds1 <- list(snp=d$snp, pvalues=pv1, MAF=maf, type="cc", N=79869, s=12024/79869)
  n_eqtl <- as.integer(median(d$eqtl_n, na.rm=TRUE))
  ds2 <- list(snp=d$snp, pvalues=pv2, MAF=maf, type="quant", N=n_eqtl)
  out <- suppressWarnings(coloc.abf(ds1, ds2, p1=1e-4, p2=1e-4, p12=1e-5))
  sm <- out$summary
  cat(sprintf("%-8s SNPs=%3d Nqtl=%d H1=%.3g H2=%.3g H3=%.4f H4=%.4f\n",
      gene, nrow(d), n_eqtl, sm["PP.H1.abf"], sm["PP.H2.abf"], sm["PP.H3.abf"], sm["PP.H4.abf"]))
  res <- rbind(res, data.frame(gene=gene, n_snp=nrow(d), n_eqtl=n_eqtl,
             H1=as.numeric(sm["PP.H1.abf"]),H2=as.numeric(sm["PP.H2.abf"]),
             H3=as.numeric(sm["PP.H3.abf"]),H4=as.numeric(sm["PP.H4.abf"])))
}
write.csv(res, "ortho_coloc_results.csv", row.names=FALSE)
cat("Saved ortho_coloc_results.csv\n")
