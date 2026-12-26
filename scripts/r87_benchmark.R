#!/usr/bin/env Rscript
# R87 (revised): Simulation benchmark for lead-centred subset-selection inflation of coloc PP.H4
# Design: keep the REAL NUDT5 pQTL p-value vector, MAFs, positions, N and s completely fixed;
# regenerate an INDEPENDENT GDM association field (single lead + AR1 noise) at the real
# lead position, so the null of NO shared causal variant is exact by construction.
# Compare full paired-region (536 SNPs) vs real GDM-lead +/-50 kb (262 SNPs) coloc.abf.
suppressPackageStartupMessages(library(coloc))
set.seed(20261226)

base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc/r76_windows"
w0 <- read.delim(file.path(base, "W0_decode_full_2mb.tsv"), stringsAsFactors = FALSE)
w4 <- read.delim(file.path(base, "W4_gdm_lead_pm50kb.tsv"), stringsAsFactors = FALSE)
n <- nrow(w0)
pos <- w0$pos
N_G <- 79869; S_G <- 12024 / 79869; N_P <- 35378
P12 <- c(1e-6, 1e-5, 1e-4)
idx_full <- seq_len(n)
idx_w4 <- match(w4$snp, w0$snp)
GDM_LEAD_POS <- 12261372      # rs4747971, real discovery GDM lead (P ~ 2e-6)
Z_GDM <- qnorm(2e-6 / 2, lower.tail = FALSE)   # 4.753

ar1_noise <- function(m, rho = 0.5) {
  e <- rnorm(m); x <- numeric(m); x[1] <- e[1]
  for (i in 2:m) x[i] <- rho * x[i - 1] + sqrt(1 - rho^2) * e[i]
  x
}

# Independent GDM field: single lead at lead_pos with amplitude Z_GDM, narrow shape,
# plus AR1-correlated background noise. Independent of the real pQTL vector.
sim_gwas <- function(lead_pos, sigma = 2500) {
  z <- Z_GDM * exp(-0.5 * ((pos - lead_pos) / sigma)^2) + ar1_noise(n, rho = 0.45)
  pmin(1, 2 * pnorm(-abs(z)))
}

run_rule <- function(gp, pp, idx, p12) {
  ds1 <- list(snp = w0$snp[idx], pvalues = gp[idx], N = N_G, s = S_G,
              MAF = w0$gwas_eaf[idx], type = "cc")
  ds2 <- list(snp = w0$snp[idx], pvalues = pp[idx], N = N_P,
              MAF = w0$pqtl_maf[idx], type = "quant")
  suppressWarnings(capture.output(
    out <- coloc.abf(ds1, ds2, p1 = 1e-4, p2 = 1e-4, p12 = p12)))
  unname(out$summary["PP.H4.abf"])
}

cat(sprintf("backbone n=%d, FULL=%d, real W4=%d, Z_GDM=%.3f\n",
            n, length(idx_full), length(idx_w4), Z_GDM))
cat(sprintf("real W0 H4(p12=1e-5)=%.4f, real W4 H4(p12=1e-5)=0.9512 (reference)\n",
            run_rule(w0$gwas_p, w0$pqtl_p, idx_full, 1e-5)))

# ---------- Part A: exact null (independent GDM vs real pQTL), 500 reps ----------
B <- 500
resA <- data.frame()
for (b in seq_len(B)) {
  gp <- sim_gwas(GDM_LEAD_POS)
  for (p12 in P12) {
    resA <- rbind(resA,
      data.frame(iter = b, p12 = p12, rule = "FULL", PP_H4 = run_rule(gp, w0$pqtl_p, idx_full, p12)),
      data.frame(iter = b, p12 = p12, rule = "GDM_LEAD_50KB", PP_H4 = run_rule(gp, w0$pqtl_p, idx_w4, p12)))
  }
}
write.csv(resA, "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r87_main_null.csv", row.names = FALSE)

# ---------- Part B: lead-to-pQTL-peak separation sweep, 200 reps, p12=1e-5 ----------
PQTL_PEAK <- 12167800
dists <- c(0, 25, 50, 85, 100, 150, 180)  # kb from pQTL peak centre
Bs <- 200
resB <- data.frame()
for (d in dists) {
  lp <- PQTL_PEAK + d * 1000
  idx_w <- which(abs(pos - lp) <= 50000)
  if (length(idx_w) < 50) next
  for (b in seq_len(Bs)) {
    gp <- sim_gwas(lp)
    resB <- rbind(resB, data.frame(
      sep_kb = d, iter = b, n_sub = length(idx_w),
      PP_H4_FULL = run_rule(gp, w0$pqtl_p, idx_full, 1e-5),
      PP_H4_SUB  = run_rule(gp, w0$pqtl_p, idx_w, 1e-5)))
  }
}
write.csv(resB, "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r87_separation_sweep.csv", row.names = FALSE)

cat("\n=== Part A: exact null (500 reps, independent GDM vs real pQTL) ===\n")
for (p12 in P12) {
  a <- resA[resA$p12 == p12, ]
  f <- a$PP_H4[a$rule == "FULL"]
  s <- a$PP_H4[a$rule == "GDM_LEAD_50KB"]
  cat(sprintf("p12=%-6g FULL: median=%.4f mean=%.4f P(>0.8)=%.3f | SUB: median=%.4f mean=%.4f P(>0.8)=%.3f | mean ratio=%.1fx | median ratio=%.1fx\n",
              p12, median(f), mean(f), mean(f > 0.8), median(s), mean(s), mean(s > 0.8),
              mean(s) / max(mean(f), 1e-12), median(s) / max(median(f), 1e-12)))
}
cat("\n=== Part B: separation sweep (200 reps, p12=1e-5) ===\n")
for (d in unique(resB$sep_kb)) {
  b <- resB[resB$sep_kb == d, ]
  cat(sprintf("sep=%3d kb n_sub=%3d FULL: median=%.4f mean=%.4f P(>0.8)=%.3f | SUB: median=%.4f mean=%.4f P(>0.8)=%.3f\n",
              d, b$n_sub[1], median(b$PP_H4_FULL), mean(b$PP_H4_FULL), mean(b$PP_H4_FULL > 0.8),
              median(b$PP_H4_SUB), mean(b$PP_H4_SUB), mean(b$PP_H4_SUB > 0.8)))
}
