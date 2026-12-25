#!/usr/bin/env Rscript
# R23c: SuSiE-RSS fine-mapping of CDKAL1 (fetal PW vs Gu GDM) and GLIS3 (maternal PW
# vs Gu GDM) with ancestry-matched 1000G phase3 reference LD (EAS=CHB+CHS for Gu2025
# Chinese; EUR for EGG European), followed by coloc.susie credible-set-level
# colocalization and an LD-reference sensitivity check (Gu under EAS vs EUR LD).
suppressMessages({library(susieR); library(coloc)})
options(stringsAsFactors=FALSE)

D22 <- "/tmp/r22"; D23 <- "/tmp/r23"
OUT <- "/workspace/GDM_evidence_boundary_repo/results"
pairs <- list(
  list(gene="CDKAL1", tsv="rs9348441_fetal.tsv",  pwtag="fetal_pw",    chrom="6", chrpos="6:20680678"),
  list(gene="GLIS3",  tsv="rs10758593_maternal.tsv", pwtag="maternal_pw", chrom="9", chrpos="9:4292083")
)

read_tsv <- function(path) {
  h <- strsplit(readLines(path, n=1), "\t")[[1]]
  h <- trimws(h)
  m <- read.delim(path, header=FALSE, skip=1, col.names=h, check.names=FALSE)
  m[] <- lapply(m, trimws)
  m
}

read_ldpanel <- function(path) {
  m <- read.delim(path, header=FALSE, check.names=FALSE,
                  col.names=c("rs","pos","ref","alt","gts"))
  g <- strsplit(m$gts, ",")
  mat <- do.call(rbind, lapply(g, function(x) as.numeric(x)))  # SNPs x samples
  colnames(mat) <- NULL
  list(rs=m$rs, pos=as.numeric(m$pos), ref=m$ref, alt=m$alt, dose=mat)
}

run_one <- function(sp) {
  tsv <- read_tsv(file.path(D22, sp$tsv))
  eas <- read_ldpanel(file.path(D23, paste0("ld_chr", sp$chrom, "_eas.tsv")))
  eur <- read_ldpanel(file.path(D23, paste0("ld_chr", sp$chrom, "_eur.tsv")))
  pm <- read.delim(file.path(D23, paste0("posmap_", sp$tsv)), check.names=FALSE)
  pm$pos37 <- as.numeric(pm$pos37)

  prep2 <- function(panel, beta_col, se_col, eaf_col) {
    m <- match(tsv$rsid, pm$rs)
    p37 <- pm$pos37[m]
    ea <- pm$ea[m]
    i <- match(p37, panel$pos)
    keep <- !is.na(i) & !is.na(p37)
    idx <- i[keep]
    d <- panel$dose[idx, , drop=FALSE]      # SNPs x samples, dosage on panel ALT
    pref <- panel$ref[idx]; palt <- panel$alt[idx]
    s_ea <- ea[keep]
    align <- rep(1, nrow(d))
    align[!is.na(s_ea) & s_ea == pref] <- -1  # effect allele = panel REF -> flip
    bad <- !is.na(s_ea) & !(s_ea %in% palt) & !(s_ea %in% pref)
    if (any(bad)) d[bad, ] <- NA
    flipr <- align == -1
    if (any(flipr)) d[flipr, ] <- 2 - d[flipr, , drop=FALSE]
    af <- rowMeans(d, na.rm=TRUE) / 2
    ok <- !is.na(af) & af > 0.01 & af < 0.99 & !bad & (rowSums(is.na(d)) == 0)
    d <- d[ok, , drop=FALSE]; af <- af[ok]
    rs <- tsv$rsid[keep][ok]
    b <- as.numeric(tsv[[beta_col]][keep]); b <- b[ok]
    s2 <- as.numeric(tsv[[se_col]][keep]); s2 <- s2[ok]
    eaf <- as.numeric(tsv[[eaf_col]][keep]); eaf <- eaf[ok]
    fl <- !is.na(af) & !is.na(eaf) & (abs(af - eaf) > 0.45)  # residual direction check
    if (any(fl)) { d[fl, ] <- 2 - d[fl, , drop=FALSE]; b[fl] <- -b[fl]; af[fl] <- 1 - af[fl] }
    list(rs=rs, pos=p37[ok], dose=d, beta=b, se=s2, eaf=eaf, af=af)
  }

  gu <- prep2(eas, "gu_beta", "gu_se", "gu_eaf")
  pw <- prep2(eur, "ma_beta", "ma_se", "ma_eaf")
  common <- intersect(gu$rs, pw$rs)
  cat(sp$gene, ": EAS-panel SNPs =", length(gu$rs), " EUR-panel SNPs =", length(pw$rs),
      " common =", length(common), "\n", sep="")
  gi <- match(common, gu$rs); pi <- match(common, pw$rs)

  R_gu <- cor(t(gu$dose[gi, , drop=FALSE])); diag(R_gu) <- 1
  R_pw <- cor(t(pw$dose[pi, , drop=FALSE])); diag(R_pw) <- 1
  pos <- common
  dimnames(R_gu) <- list(pos, pos); dimnames(R_pw) <- list(pos, pos)
  z_gu <- gu$beta[gi] / gu$se[gi]
  z_pw <- pw$beta[pi] / pw$se[pi]

  n_gu <- 79869; n_pw <- if (sp$pwtag == "fetal_pw") 65405 else 60625
  fit_gu <- susie_rss(z_gu, R_gu, n=n_gu, L=10, maxit=1000, verbose=FALSE)
  fit_pw <- susie_rss(z_pw, R_pw, n=n_pw, L=10, maxit=1000, verbose=FALSE)

  cs <- function(fit, rs) {
    out <- lapply(seq_along(fit$sets$cs), function(k) {
      v <- fit$sets$cs[[k]]
      if (length(v) == 0) return(NULL)
      pv <- fit$pip[v]
      pv[is.na(pv)] <- 0
      data.frame(cs=as.integer(k), rsid=as.character(rs[v]), pip=as.numeric(pv),
                 lead_rsid=as.character(rs[v[which.max(pv)]]),
                 purity=as.numeric({ pp <- fit$sets$purity
        pv <- tryCatch(if (is.null(pp)) NA_real_ else if (is.data.frame(pp) || is.matrix(pp)) min(pp[k, ], na.rm=TRUE) else pp[k], error=function(e) NA_real_)
        if (is.null(pv) || length(pv)==0) NA_real_ else pv }),
                 nvar=as.integer(length(v)), stringsAsFactors=FALSE)
    })
    out <- Filter(Negate(is.null), out)
    if (length(out)) do.call(rbind, out) else data.frame(cs=integer(), rsid=character(), pip=numeric(), lead_rsid=character(), purity=numeric(), nvar=integer())
  }
  cs_gu <- cs(fit_gu, pos)
  cs_pw <- cs(fit_pw, pos)

  # coloc.susie at credible-set level
  d1 <- list(snp=pos, position=pos, beta=gu$beta[gi], varbeta=gu$se[gi]^2,
             type="cc", s=0.1506, LD=R_gu, N=n_gu)
  d2 <- list(snp=pos, position=pos, beta=pw$beta[pi], varbeta=pw$se[pi]^2,
             type="quant", LD=R_pw, N=n_pw, MAF=pw$eaf[pi])
  cs_res <- tryCatch(coloc.susie(d1, d2), error=function(e) {cat("coloc.susie error:", conditionMessage(e), "\n"); NULL})

  # LD-reference sensitivity: Gu z under EUR LD
  guE <- prep2(eur, "gu_beta", "gu_se", "gu_eaf")
  commonE <- intersect(guE$rs, gu$rs)
  giE <- match(commonE, guE$rs); g0 <- match(commonE, gu$rs)
  R_guE <- cor(t(guE$dose[giE, , drop=FALSE])); diag(R_guE) <- 1
  fit_guE <- susie_rss(z_gu[g0], R_guE, n=n_gu, L=10, maxit=1000, verbose=FALSE)
  posE <- commonE
  dimnames(R_guE) <- list(posE, posE)
  cs_guE <- do.call(rbind, lapply(seq_along(fit_guE$sets$cs), function(k) {
    v <- fit_guE$sets$cs[[k]]
    pp <- fit_guE$sets$purity
    pv <- tryCatch(if (is.null(pp)) NA_real_ else if (is.data.frame(pp) || is.matrix(pp)) min(pp[k, ], na.rm=TRUE) else pp[k], error=function(e) NA_real_)
    if (is.null(pv) || length(pv)==0) pv <- NA_real_
    data.frame(cs=as.integer(k), rsid=as.character(posE[v]), pip=as.numeric(fit_guE$pip[v]),
               lead_rsid=as.character(posE[v[which.max(fit_guE$pip[v])]]),
               purity=as.numeric(pv), nvar=as.integer(length(v)), stringsAsFactors=FALSE)
  }))

  res <- list(gene=sp$gene, chrpos=sp$chrpos,
              n_snp_eas=length(gu$rs), n_snp_eur=length(pw$rs), n_common=length(common),
              cs_gu=cs_gu, cs_pw=cs_pw, cs_gu_eurld=cs_guE,
              coloc_susie=if (!is.null(cs_res)) cs_res$summary else NULL,
              n_cs_gu=nrow(cs_gu), n_cs_pw=nrow(cs_pw))
  res
}

results <- lapply(pairs, run_one)
names(results) <- sapply(pairs, function(x) x$gene)
saveRDS(results, file.path(OUT, "R23_susie_coloc.rds"))

for (r in results) {
  cat("\n====", r$gene, "====\n")
  cat("CS Gu (EAS LD):", r$n_cs_gu, "sets; CS PW (EUR LD):", r$n_cs_pw, "sets\n")
  print(r$cs_gu)
  print(r$cs_pw)
  if (!is.null(r$coloc_susie)) {
    for (nm in names(r$coloc_susie)) {
      s <- r$coloc_susie[[nm]]
      h4 <- if (is.list(s$PP.H4)) s$PP.H4[[1]] else s$PP.H4[1]
      cat("coloc.susie", nm, ": PP.H4=", signif(h4, 3), " NSNP=", s$nsnps,
          " RSID=", paste(s$rsid, collapse=","), "\n", sep="")
    }
  }
  cat("Gu CS under EUR LD (sensitivity):", nrow(r$cs_gu_eurld), "sets\n")
  print(r$cs_gu_eurld)
}
cat("\nsaved RDS\n")
