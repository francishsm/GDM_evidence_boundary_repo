suppressPackageStartupMessages(library(coloc))
base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion"
genes <- c("GLIS3","PAX4","SLC30A8","KCNJ11","MTNR1B","DGKB","CDKAL1","PCSK1","FOXA2","NUDT5","MYO5C")
targets <- c("GenDiP_EAS","GenDiP_EUR")
cat("gene\ttarget\tn\tH4_p12e5\tH4_p12e6\tH3_p12e5\tmaxSNP_H4\n")
for (g in genes) for (t in targets) {
  f <- file.path(base, sprintf("R12_coloc_%s_%s.tsv", g, t))
  if (!file.exists(f)) next
  d <- read.table(f, header=TRUE)
  if (nrow(d) < 20) { cat(sprintf("%s\t%s\t%d\tNA\tNA\tNA\tNA\n", g, t, nrow(d))); next }
  g1 <- list(beta=d$beta1, varbeta=d$var1, MAF=d$eaf, type="cc", N=79869, s=12024/79869, snp=seq_len(nrow(d)))
  g2 <- list(beta=d$beta2, varbeta=d$var2, MAF=d$eaf, type="cc",
             N=if (t=="GenDiP_EAS") 27632 else 766250,
             s=if (t=="GenDiP_EAS") 4346/27632 else 29640/766250,
             snp=seq_len(nrow(d)))
  a5 <- suppressWarnings(coloc.abf(g1,g2,p1=1e-4,p2=1e-4,p12=1e-5))
  a6 <- suppressWarnings(coloc.abf(g1,g2,p1=1e-4,p2=1e-4,p12=1e-6))
  cat(sprintf("%s\t%s\t%d\t%.6f\t%.6f\t%.6f\t%.6f\n", g, t, nrow(d),
      as.numeric(a5$summary["PP.H4.abf"]), as.numeric(a6$summary["PP.H4.abf"]),
      as.numeric(a5$summary["PP.H3.abf"]), max(a5$results$SNP.PP.H4)))
}
