#!/usr/bin/env Rscript
# R103b (P1-G2): Hukku-style data-estimated priors for the NUDT5 full paired region
# and four cross-check genes. Estimates p1, p2, p12 from the observed data
# (Storey pi0 + positional clustering of signals + overlap enrichment), then
# reruns P-value-mode coloc.abf and compares with the standard-prior results.
suppressPackageStartupMessages({library(coloc)})
ART <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"

pi0_storey <- function(pvals, lambdas = seq(0.05, 0.5, by = 0.05)) {
  M <- length(pvals)
  pis <- sapply(lambdas, function(l) sum(pvals > l) / (M * (1 - l)))
  # extrapolate to lambda=1 via linear fit on the flattest region
  ok <- pis > 0 & pis < 1
  if (sum(ok) < 2) return(1)
  fit <- lm(pis[ok] ~ lambdas[ok])
  max(0.001, min(1, coef(fit)[2] + coef(fit)[1] * 1))
}

estimate_priors <- function(pos, p1v, p2v, M, sigp1 = 1e-4, sigp2 = 5e-8) {
  est <- list()
  # distinct signal clusters per trait (gap > 100 kb)
  clusfun <- function(pos, p, thr) {
    idx <- which(p < thr)
    if (length(idx) == 0) return(0)
    o <- order(pos[idx]); s <- pos[idx][o]
    1 + sum(diff(s) > 1e5)
  }
  n1 <- clusfun(pos, p1v, sigp1); n2 <- clusfun(pos, p2v, sigp2)
  est$p1 <- max(1e-6, min(1e-2, n1 / M))
  est$p2 <- max(1e-6, min(1e-2, n2 / M))
  # overlap enrichment for p12
  both <- sum(p1v < sigp1 & p2v < sigp2)
  expected <- n1 * n2 / M
  fold <- if (expected > 0) max(1, both / expected) else 1
  est$p12 <- max(1e-8, min(1e-2, est$p1 * est$p2 * fold))
  est$n_signals_trait1 <- n1; est$n_signals_trait2 <- n2
  est$overlap_obs <- both; est$overlap_expected <- expected; est$fold_enrichment <- fold
  est
}

run_gene <- function(file, label, M = NULL) {
  d <- read.delim(file)
  # join positions where available
  pos <- NULL
  gr <- file.path(ART, "gwas_regions", paste0(label, ".tsv"))
  if (file.exists(gr)) {
    g <- read.delim(gr)
    i <- match(d$snp, g$rsid)
    pos <- g$pos[i]
  }
  if (is.null(pos) || all(is.na(pos))) {
    # fall back: order-based pseudo positions (flagged)
    pos <- seq_len(nrow(d)); posflag <- TRUE
  } else posflag <- FALSE
  M <- if (is.null(M)) nrow(d) else M
  n1 <- 79869; s1 <- 12024 / n1
  n2 <- median(d$eqtl_n, na.rm = TRUE)
  ds1 <- list(snp = d$snp, pvalues = pmax(d$gwas_p, 1e-300), MAF = d$gwas_eaf, type = "cc", N = n1, s = s1)
  ds2 <- list(snp = d$snp, pvalues = pmax(d$eqtl_p, 1e-300), MAF = d$gwas_eaf, type = "quant", N = n2)
  est <- estimate_priors(pos, d$gwas_p, d$eqtl_p, M)
  rows <- list()
  addrow <- function(name, pr) {
    c0 <- coloc.abf(ds1, ds2, p1 = pr[1], p2 = pr[2], p12 = pr[3])
    rows[[length(rows) + 1]] <<- data.frame(gene = label, variant = name,
      p1 = pr[1], p2 = pr[2], p12 = pr[3],
      PP.H0 = as.numeric(c0$summary["PP.H0.abf"]), PP.H1 = as.numeric(c0$summary["PP.H1.abf"]),
      PP.H2 = as.numeric(c0$summary["PP.H2.abf"]), PP.H3 = as.numeric(c0$summary["PP.H3.abf"]),
      PP.H4 = as.numeric(c0$summary["PP.H4.abf"]), nsnps = M, pos_estimated = posflag)
  }
  addrow("standard p1=p2=1e-4,p12=1e-5", c(1e-4, 1e-4, 1e-5))
  addrow("data_estimated", c(est$p1, est$p2, est$p12))
  addrow("data_estimated_x3", c(min(1e-2, 3 * est$p1), min(1e-2, 3 * est$p2), min(1e-2, 3 * est$p12)))
  addrow("data_estimated_div3", c(est$p1 / 3, est$p2 / 3, est$p12 / 3))
  attr(rows, "est") <- est
  list(rows = do.call(rbind, rows), est = est)
}

targets <- list(
  NUDT5_full = file.path(ART, "aligned4_NUDT5.tsv"),
  NUDT5_susiepanel = file.path(ART, "aligned4susie_NUDT5.tsv"),
  MYO5C = file.path(ART, "aligned4susie_MYO5C.tsv"),
  KCNJ11 = file.path(ART, "aligned4susie_KCNJ11.tsv"),
  GLIS3 = file.path(ART, "aligned4susie_GLIS3.tsv"),
  CDKAL1 = file.path(ART, "aligned4susie_CDKAL1.tsv")
)
alldf <- data.frame(); ests <- list()
for (nm in names(targets)) {
  lab <- sub("_full|_susiepanel", "", nm)
  r <- try(run_gene(targets[[nm]], lab), silent = TRUE)
  if (inherits(r, "try-error")) { cat(nm, "FAILED:", conditionMessage(attr(r, "condition")), "\n"); next }
  r$rows$panel <- nm
  alldf <- rbind(alldf, r$rows)
  ests[[nm]] <- r$est
  cat("==", nm, "==\n"); print(r$rows[, c("variant", "PP.H3", "PP.H4")]); cat("est p1,p2,p12 =", signif(c(r$est$p1, r$est$p2, r$est$p12), 3), "\n")
}
write.csv(alldf, file.path(ART, "r103_estimated_priors_coloc.csv"), row.names = FALSE)
# summary
stab <- do.call(rbind, lapply(split(alldf, alldf$panel), function(o) {
  std <- o$PP.H4[o$variant == "standard p1=p2=1e-4,p12=1e-5"]
  dde <- o$PP.H4[o$variant == "data_estimated"]
  data.frame(panel = o$panel[1], PP4_standard = std, PP4_data_estimated = dde,
             decision_flip = xor(std > 0.8, dde > 0.8))
}))
cat("\n== SUMMARY ==\n"); print(stab)
write.csv(stab, file.path(ART, "r103_estimated_priors_summary.csv"), row.names = FALSE)
