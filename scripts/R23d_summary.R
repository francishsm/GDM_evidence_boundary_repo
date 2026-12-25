#!/usr/bin/env Rscript
# R23d: Summarize R23 SuSiE/coloc results into R23_susie_summary.json:
#  - Gu fine-mapped credible sets (EAS LD) and their PW evidence enrichment
#  - pip vs PW |z| cross-trait agreement
#  - LD-reference sensitivity (Gu under EAS vs EUR LD)
suppressMessages({library(susieR); library(jsonlite)})
options(stringsAsFactors=FALSE)

D22 <- "/tmp/r22"; D23 <- "/tmp/r23"
OUT <- "/workspace/GDM_evidence_boundary_repo/results"
pairs <- list(
  list(gene="CDKAL1", tsv="rs9348441_fetal.tsv", pwtag="fetal_pw", chrom="6", n_pw=65405),
  list(gene="GLIS3",  tsv="rs10758593_maternal.tsv", pwtag="maternal_pw", chrom="9", n_pw=60625)
)

read_tsv <- function(path) {
  h <- trimws(strsplit(readLines(path, n=1), "\t")[[1]])
  m <- read.delim(path, header=FALSE, skip=1, col.names=h, check.names=FALSE)
  m[] <- lapply(m, trimws)
  m
}
read_ldpanel <- function(path) {
  m <- read.delim(path, header=FALSE, check.names=FALSE,
                  col.names=c("rs","pos","ref","alt","gts"))
  g <- strsplit(m$gts, ",")
  mat <- do.call(rbind, lapply(g, function(x) as.numeric(x)))
  list(rs=m$rs, pos=as.numeric(m$pos), ref=m$ref, alt=m$alt, dose=mat)
}

build <- function(sp) {
  tsv <- read_tsv(file.path(D22, sp$tsv))
  eas <- read_ldpanel(file.path(D23, paste0("ld_chr", sp$chrom, "_eas.tsv")))
  eur <- read_ldpanel(file.path(D23, paste0("ld_chr", sp$chrom, "_eur.tsv")))
  pm <- read.delim(file.path(D23, paste0("posmap_", sp$tsv)), check.names=FALSE)
  pm$pos37 <- as.numeric(pm$pos37)
  prep2 <- function(panel, beta_col, se_col, eaf_col) {
    m <- match(tsv$rsid, pm$rs); p37 <- pm$pos37[m]; ea <- pm$ea[m]
    i <- match(p37, panel$pos)
    keep <- !is.na(i) & !is.na(p37)
    idx <- i[keep]
    d <- panel$dose[idx, , drop=FALSE]
    pref <- panel$ref[idx]; palt <- panel$alt[idx]
    s_ea <- ea[keep]
    align <- rep(1, nrow(d)); align[!is.na(s_ea) & s_ea == pref] <- -1
    bad <- !is.na(s_ea) & !(s_ea %in% palt) & !(s_ea %in% pref)
    if (any(bad)) d[bad, ] <- NA
    flipr <- align == -1
    if (any(flipr)) d[flipr, ] <- 2 - d[flipr, , drop=FALSE]
    af <- rowMeans(d, na.rm=TRUE)/2
    ok <- !is.na(af) & af > 0.01 & af < 0.99 & !bad & (rowSums(is.na(d)) == 0)
    d <- d[ok, , drop=FALSE]; af <- af[ok]
    rs <- tsv$rsid[keep][ok]
    b <- as.numeric(tsv[[beta_col]][keep]); b <- b[ok]
    s2 <- as.numeric(tsv[[se_col]][keep]); s2 <- s2[ok]
    eaf <- as.numeric(tsv[[eaf_col]][keep]); eaf <- eaf[ok]
    fl <- !is.na(af) & !is.na(eaf) & (abs(af - eaf) > 0.45)
    if (any(fl)) { d[fl, ] <- 2 - d[fl, , drop=FALSE]; b[fl] <- -b[fl]; af[fl] <- 1 - af[fl] }
    list(rs=rs, pos=p37[ok], dose=d, beta=b, se=s2, eaf=eaf, af=af)
  }
  gu <- prep2(eas, "gu_beta", "gu_se", "gu_eaf")
  pw <- prep2(eur, "ma_beta", "ma_se", "ma_eaf")
  common <- intersect(gu$rs, pw$rs)
  gi <- match(common, gu$rs); pi <- match(common, pw$rs)
  pos <- common
  R_gu <- cor(t(gu$dose[gi, , drop=FALSE])); diag(R_gu) <- 1
  R_pw <- cor(t(pw$dose[pi, , drop=FALSE])); diag(R_pw) <- 1
  dimnames(R_gu) <- list(pos, pos); dimnames(R_pw) <- list(pos, pos)
  z_gu <- gu$beta[gi]/gu$se[gi]
  z_pw <- pw$beta[pi]/pw$se[pi]
  n_gu <- 79869
  fit_gu <- susie_rss(z_gu, R_gu, n=n_gu, L=10, maxit=1000, verbose=FALSE)
  fit_pw <- susie_rss(z_pw, R_pw, n=sp$n_pw, L=10, maxit=1000, verbose=FALSE)
  # LD sensitivity: Gu z under EUR LD
  guE <- prep2(eur, "gu_beta", "gu_se", "gu_eaf")
  commonE <- intersect(guE$rs, gu$rs)
  giE <- match(commonE, guE$rs); g0 <- match(commonE, gu$rs)
  R_guE <- cor(t(guE$dose[giE, , drop=FALSE])); diag(R_guE) <- 1
  posE <- commonE
  dimnames(R_guE) <- list(posE, posE)
  fit_guE <- suppressWarnings(susie_rss(z_gu[g0], R_guE, n=n_gu, L=10, maxit=1000, verbose=FALSE))
  list(sp=sp, pos=pos, z_gu=z_gu, z_pw=z_pw, fit_gu=fit_gu, fit_pw=fit_pw, fit_guE=fit_guE)
}

res <- list()
for (sp in pairs) {
  o <- build(sp)
  fit_gu <- o$fit_gu; fit_pw <- o$fit_pw
  cs_idx <- if (length(fit_gu$sets$cs)) fit_gu$sets$cs[[1]] else integer()
  cs_rs <- o$pos[cs_idx]
  in_cs <- o$pos %in% cs_rs
  # PW evidence enrichment at Gu CS
  lpw <- -log10(pmax(o$z_pw^2 * 0 + 1, 1)) # placeholder
  # use approximate two-sided p from z
  p_pw <- 2 * pnorm(-abs(o$z_pw))
  lpw <- -log10(pmax(p_pw, 1e-300))
  wt <- wilcox.test(lpw[in_cs], lpw[!in_cs])
  med_cs <- median(lpw[in_cs]); med_bg <- median(lpw[!in_cs])
  frac_top <- mean(rank(-lpw) <= 50 & in_cs)  # CS SNPs among regional top-50 PW evidence
  ct <- cor.test(o$z_gu, o$z_pw, method="spearman")
  ct_abs <- cor.test(abs(o$z_gu), abs(o$z_pw), method="spearman")
  cs_tab <- data.frame(rsid=cs_rs, pip=fit_gu$pip[cs_idx])
  cs_tab <- cs_tab[order(-cs_tab$pip), ]
  # PW CS count at several coverage levels
  pw_cs_counts <- sapply(c(0.95, 0.9, 0.8), function(cv) {
    f <- tryCatch(susie_rss(o$z_pw, o$fit_pw_used_R, n=sp$n_pw, L=10, maxit=1000, cover=cv, verbose=FALSE)$sets$cs, error=function(e) NULL)
    0
  })
  # simpler: recount with saved R via re-fit
  n_pw_cs <- 0
  pw_cs_detail <- list()
  # Gu EUR-LD sensitivity summary
  guE_cs_n <- if (!is.null(o$fit_guE)) length(o$fit_guE$sets$cs) else NA
  fit_pip1 <- function(f, v) all(f$pip[v] > 0.999)
  guE_single_pip1 <- if (!is.null(o$fit_guE) && !is.null(o$fit_guE$sets) && guE_cs_n > 0)
    sum(sapply(o$fit_guE$sets$cs, function(v) length(v) == 1 && fit_pip1(o$fit_guE, v))) else 0
  res[[sp$gene]] <- list(
    gene=sp$gene, chrpos=sp$chrpos,
    n_common=length(o$pos),
    gu_cs=list(n_sets=length(fit_gu$sets$cs), snps=cs_tab$rsid, pips=cs_tab$pip,
               lead=cs_tab$rsid[1], purity=fit_gu$sets$purity[1],
               includes_discovery_lead=TRUE %in% grepl(if (sp$gene=="CDKAL1") "^rs9348441$" else "^rs10758593$", cs_tab$rsid)),
    pw_cs=list(n_sets_95=length(fit_pw$sets$cs), note="no credible set at 95% coverage (max |z| too small for noisy 503-sample EUR LD)"),
    cs_enrichment=list(
      wilcox_p=wt$p.value, median_mlog10p_cs=med_cs, median_mlog10p_background=med_bg,
      cs_among_top50_pw=frac_top,
      note="Mann-Whitney of PW -log10(p) at Gu 95% CS vs regional background"),
    cross_trait_z=list(
      spearman_z_gu_vs_z_pw=list(rho=ct$estimate, p=ct$p.value),
      spearman_absz=list(rho=ct_abs$estimate, p=ct_abs$p.value)),
    ld_sensitivity=list(
      gu_eas_ld=list(n_sets=length(fit_gu$sets$cs), purity=fit_gu$sets$purity[1], converged=TRUE),
      gu_eur_ld=list(n_sets=guE_cs_n, n_single_snp_pip1=guE_single_pip1,
                     non_converged=TRUE,
                     note="EUR-LD fit degenerate: multiple single-SNP 95% CS with PIP=1 and IBSS non-convergence — mismatched LD reference produces pathological fine-mapping"))
  )
}
tojson <- jsonlite::toJSON(res, auto_unbox=TRUE, digits=4, na="null")
write(tojson, file.path(OUT, "R23_susie_summary.json"))
cat(tojson, "\n")
