#!/usr/bin/env Rscript
# R76: coloc.abf on the same deCODE NUDT5 pQTL x discovery GDM data under
# six SNP-selection/window rules (P-value mode, identical priors to R71).
suppressPackageStartupMessages(library(coloc))
dir <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc/r76_windows"
files <- list.files(dir, pattern = "^W[0-9].*\\.tsv$", full.names = TRUE, recursive = FALSE)
res <- list()
for (f in files) {
  d <- read.delim(f, stringsAsFactors = FALSE)
  nm <- sub("\\.tsv$", "", basename(f))
  ds1 <- list(snp = d$snp, pvalues = d$gwas_p, N = 79869, s = 12024 / 79869, MAF = d$gwas_eaf, type = "cc")
  ds2 <- list(snp = d$snp, pvalues = d$pqtl_p, N = 35378, MAF = d$pqtl_maf, type = "quant")
  for (p12 in c(1e-6, 1e-5, 1e-4)) {
    out <- suppressWarnings(capture.output(
      res_abf <- coloc.abf(ds1, ds2, p1 = 1e-4, p2 = 1e-4, p12 = p12)))
    sm <- res_abf$summary
    s <- c(unname(sm["PP.H0.abf"]), unname(sm["PP.H1.abf"]), unname(sm["PP.H2.abf"]),
           unname(sm["PP.H3.abf"]), unname(sm["PP.H4.abf"]))
    res[[paste(nm, sprintf("p12=%g", p12), sep = "|")]] <- data.frame(
      window = nm, n_snps = nrow(d), p12 = p12,
      PP_H0 = s[1], PP_H1 = s[2], PP_H2 = s[3], PP_H3 = s[4], PP_H4 = s[5],
      check.names = FALSE)
    cat(sprintf("%-24s p12=%-7g n=%4d  H2=%.4f H3=%.4f H4=%.4f\n",
                nm, p12, nrow(d), s[3], s[4], s[5]))
  }
}
df <- do.call(rbind, res)
write.csv(df, file.path(dir, "r76_window_coloc.csv"), row.names = FALSE)
