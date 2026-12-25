#!/usr/bin/env Rscript
# R27d: GLIS3 2hG SuSiE 敏感性 - beta_0 与 beta_1 两列各跑一次, 检验 CS 数量与 lead PIP
suppressMessages(library(susieR))
R27 <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r27"
OUT <- "/workspace/GDM_evidence_boundary_repo/results"

tr <- read.delim(file.path(R27, "glis3_region_2hG.tsv"), check.names=FALSE)
tr <- tr[!duplicated(tr$rs_id), ]
pm <- read.delim("/tmp/r23/posmap_rs10758593_maternal.tsv", check.names=FALSE)
m <- match(tr$rs_id, pm$rs)
p37 <- pm$pos37[m]; ea <- pm$ea[m]; nea <- pm$nea[m]

eas <- read.delim("/tmp/r23/ld_chr9_eas.tsv", header=FALSE, check.names=FALSE,
                  col.names=c("rs","pos","ref","alt","gts"))
i <- match(p37, eas$pos)
keep <- !is.na(i) & !is.na(p37) & !is.na(ea)
d <- t(sapply(eas$gts[i[keep]], function(x) as.numeric(strsplit(x, ",")[[1]])))
pref <- eas$ref[i[keep]]; palt <- eas$alt[i[keep]]; s_ea <- ea[keep]
align <- rep(1, nrow(d)); align[!is.na(s_ea) & s_ea == pref] <- -1
bad <- !is.na(s_ea) & !(s_ea %in% palt) & !(s_ea %in% pref)
d[bad, ] <- NA
flip <- align == -1
if (any(flip)) d[flip, ] <- 2 - d[flip, , drop=FALSE]
af <- rowMeans(d, na.rm=TRUE) / 2
ok <- !is.na(af) & af > 0.01 & af < 0.99 & !bad & rowSums(is.na(d)) == 0

sub <- tr[keep, ][ok, ]
af <- af[ok]
LD <- cor(t(d[ok, ])); diag(LD) <- 1
cat("n SNPs:", nrow(sub), "\n")

run_susie <- function(bcol, secol, tag) {
  b <- as.numeric(sub[[bcol]]); se <- as.numeric(sub[[secol]])
  ok2 <- is.finite(b) & is.finite(se) & se > 0
  b <- b[ok2]; se <- se[ok2]; L <- LD[ok2, ok2]
  s <- try(susie_rss(b, L, se, n=as.numeric(sub$n[ok2][1]), L=5,
                     estimate_prior_variance=TRUE), silent=TRUE)
  if (inherits(s, "try-error")) { cat(tag, "FAILED\n"); return(list(tag=tag, ncs=0)) }
  cs <- susie_get_cs(s, Xcorr=L)
  pips <- s$pip
  lead_idx <- which(sub$rs_id[ok2] == "rs10758593" & ok2)
  li <- match("rs10758593", sub$rs_id[ok2])
  res <- list(tag=tag, ncs=length(cs$cs), sizes=lapply(cs$cs, length),
              lead_pip=if (!is.na(li)) pips[li] else NA,
              purity=unlist(lapply(cs$cs, function(v) {
                if (length(v) < 2) return(1) else max(abs(cor(t(d[ok2, ][v, ]))))
              })))
  cat(tag, ": nCS=", res$ncs, " lead PIP=", res$lead_pip, " CS sizes=", paste(unlist(res$sizes), collapse=","), "\n", sep="")
  res
}
r1 <- run_susie("beta_0", "se_0", "beta_0")
r2 <- run_susie("beta_1", "se_1", "beta_1")
saveRDS(list(beta_0=r1, beta_1=r2), file.path(OUT, "R27_glis3_2hG_susie.rds"))
cat("done\n")
