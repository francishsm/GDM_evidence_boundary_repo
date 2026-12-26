#!/usr/bin/env Rscript
# R93/P2-7: parameter-grid generalisation of the R87 exact-null lead-centred inflation.
# Fix the REAL NUDT5 pQTL vector / 536-SNP backbone; regenerate an independent GDM field
# across a grid of lead amplitudes (Z), AR1 noise (rho), and p12 priors.
# Question: is the ~27x inflation a tuning artefact or robust across the parameter grid?
suppressPackageStartupMessages(library(coloc))
set.seed(20261227)

base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc/r76_windows"
w0 <- read.delim(file.path(base, "W0_decode_full_2mb.tsv"), stringsAsFactors = FALSE)
w4 <- read.delim(file.path(base, "W4_gdm_lead_pm50kb.tsv"), stringsAsFactors = FALSE)
n <- nrow(w0); pos <- w0$pos
N_G <- 79869; S_G <- 12024 / 79869; N_P <- 35378
idx_full <- seq_len(n); idx_w4 <- match(w4$snp, w0$snp)
GDM_LEAD_POS <- 12261372
PQTL_PEAK <- 12167800
SIGMA <- 2500

ar1_noise <- function(m, rho) {
  e <- rnorm(m); x <- numeric(m); x[1] <- e[1]
  for (i in 2:m) x[i] <- rho * x[i - 1] + sqrt(1 - rho^2) * e[i]
  x
}
sim_gwas <- function(lead_pos, Z, rho) {
  z <- Z * exp(-0.5 * ((pos - lead_pos) / SIGMA)^2) + ar1_noise(n, rho)
  pmin(1, 2 * pnorm(-abs(z)))
}
run_rule <- function(gp, pp, idx, p12) {
  ds1 <- list(snp=w0$snp[idx], pvalues=gp[idx], N=N_G, s=S_G, MAF=w0$gwas_eaf[idx], type="cc")
  ds2 <- list(snp=w0$snp[idx], pvalues=pp[idx], N=N_P, MAF=w0$pqtl_maf[idx], type="quant")
  suppressWarnings(capture.output(out <- coloc.abf(ds1, ds2, p1=1e-4, p2=1e-4, p12=p12)))
  unname(out$summary["PP.H4.abf"])
}

Zs <- c(3.5, 4.753, 6.0)      # weaker / observed / stronger GDM lead
Rhos <- c(0.30, 0.45, 0.60)   # background LD-proxy noise
P12s <- c(1e-6, 1e-5, 1e-4)
B <- 200
res <- data.frame()
for (Z in Zs) for (rho in Rhos) {
  for (b in seq_len(B)) {
    gp <- sim_gwas(GDM_LEAD_POS, Z, rho)
    for (p12 in P12s) {
      res <- rbind(res,
        data.frame(Z=Z, rho=rho, p12=p12, iter=b,
          FULL=run_rule(gp, w0$pqtl_p, idx_full, p12),
          SUB =run_rule(gp, w0$pqtl_p, idx_w4,   p12)))
    }
  }
  cat(sprintf("Z=%.3f rho=%.2f done\n", Z, rho)); flush.console()
}
out <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r93_grid_generalisation.csv"
write.csv(res, out, row.names=FALSE)

agg <- do.call(rbind, lapply(split(res, list(res$Z, res$rho, res$p12), drop=TRUE), function(d) {
  data.frame(Z=d$Z[1], rho=d$rho[1], p12=d$p12[1], n=nrow(d),
    FULL_med=median(d$FULL), FULL_p08=mean(d$FULL>0.8),
    SUB_med=median(d$SUB),  SUB_p08=mean(d$SUB>0.8),
    med_ratio=median(d$SUB)/max(median(d$FULL),1e-12))
}))
write.csv(agg, "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r93_grid_summary.csv", row.names=FALSE)
cat("\n=== grid summary (FULL P(H4>0.8) max =", max(agg$FULL_p08), ") ===\n")
print(agg[order(agg$Z, agg$rho, agg$p12), ], row.names=FALSE, digits=4)
