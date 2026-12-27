suppressPackageStartupMessages({library(coloc)})
D <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000"
d <- read.delim(file.path(D,"r105_hkdc1_mqtl_gdm.tsv"))
# split by CpG panel and combined
run <- function(dd, label) {
  dd <- dd[!duplicated(dd$snp) & !is.na(dd$gwas_eaf) & dd$gwas_eaf>0 & dd$gwas_eaf<1 & !is.na(dd$mq_eaf) & dd$mq_eaf>0 & dd$mq_eaf<1,]
  if (nrow(dd) < 40) { cat(label, "too few SNPs:", nrow(dd), "\n"); return(invisible()) }
  n2n <- median(dd$mq_n, na.rm=TRUE)
  ds1 <- list(snp=dd$snp, pvalues=pmax(as.numeric(dd$gwas_p),1e-300), MAF=as.numeric(dd$gwas_eaf), type="cc", N=79869, s=12024/79869)
  ds2 <- list(snp=dd$snp, pvalues=pmax(as.numeric(dd$mq_p),1e-300), MAF=as.numeric(dd$mq_eaf), type="quant", N=n2n)
  c0 <- suppressWarnings(coloc.abf(ds1, ds2, p1=1e-4, p2=1e-4, p12=1e-5))
  cat(label, "nSNPs", nrow(dd), "N_mqtl", n2n,
      "H0", signif(c0$summary["PP.H0.abf"],3), "H3", signif(c0$summary["PP.H3.abf"],3),
      "H4", signif(c0$summary["PP.H4.abf"],3), "\n")
}
run(d, "HKDC1_combined")
run(d[d$cpg=="cg05532178",], "cg05532178")
run(d[d$cpg=="cg11762346",], "cg11762346")
