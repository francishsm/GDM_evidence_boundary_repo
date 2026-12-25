suppressPackageStartupMessages(library(coloc))
files <- list.files("gdm_genome_discmatched", pattern="\\.tsv$", full.names=TRUE)
res <- data.frame()
for (f in files) {
  gene <- sub("\\.tsv$","",basename(f))
  d <- read.delim(f, stringsAsFactors=FALSE)
  if (nrow(d) < 10) next
  pv1 <- pmax(pmin(d$p_gdm, 1-1e-12), 1e-300)
  pv2 <- pmax(pmin(d$p_qtl, 1-1e-12), 1e-300)
  maf <- pmin(d$maf, 1-d$maf)
  ok <- maf>0.001 & maf<0.999 & !is.na(pv1) & !is.na(pv2)
  d<-d[ok,]; pv1<-pv1[ok]; pv2<-pv2[ok]; maf<-maf[ok]
  Nd <- median(d$n_gdm, na.rm=TRUE)
  Nq <- median(d$n_qtl, na.rm=TRUE)
  ds1 <- list(snp=seq_len(nrow(d)), pvalues=pv1, MAF=maf, type="cc", N=Nd, s=4346/Nd)
  ds2 <- list(snp=seq_len(nrow(d)), pvalues=pv2, MAF=maf, type="quant", N=Nq)
  out <- suppressWarnings(coloc.abf(ds1, ds2, p1=1e-4, p2=1e-4, p12=1e-5))
  sm <- out$summary
  cat(sprintf("%-8s SNPs=%3d Ngdm=%d Nqtl=%d H1=%.3g H2=%.3g H3=%.4f H4=%.4f\n",
      gene, nrow(d), as.integer(Nd), as.integer(Nq), sm["PP.H1.abf"], sm["PP.H2.abf"], sm["PP.H3.abf"], sm["PP.H4.abf"]))
  res <- rbind(res, data.frame(gene=gene, n_snp=nrow(d), n_gdm=as.integer(Nd), n_qtl=as.integer(Nq),
             H1=as.numeric(sm["PP.H1.abf"]),H2=as.numeric(sm["PP.H2.abf"]),
             H3=as.numeric(sm["PP.H3.abf"]),H4=as.numeric(sm["PP.H4.abf"])))
}
write.csv(res, "gdm_genome_discmatched/coloc_discmatched_results.csv", row.names=FALSE)
