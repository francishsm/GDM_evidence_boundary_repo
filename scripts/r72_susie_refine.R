#!/usr/bin/env Rscript
# R72d: SuSiE refine 重跑 — 追求 5/5 基因收敛
# susie_rss(refine=TRUE), L 网格加密, 并记录每基因最优 L 的 H4_susie
suppressPackageStartupMessages({library(coloc); library(susieR)})
base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"
genes <- c("NUDT5","MYO5C","KCNJ11","GLIS3","CDKAL1")
res <- data.frame()
for (g in genes) {
  ldf <- file.path(base, paste0("ld_",g,".csv"))
  af  <- file.path(base, paste0("aligned4susie_",g,".tsv"))
  d  <- read.delim(af); ld <- as.matrix(read.csv(ldf, row.names=1))
  z1 <- d$gwas_beta/d$gwas_se; z2 <- d$eqtl_z
  n2 <- median(d$eqtl_n, na.rm=TRUE)
  for (L in c(3,5,8,12,15)) {
    warn1 <- NULL; warn2 <- NULL
    s1 <- withCallingHandlers(
      susie_rss(z=z1, R=ld, n=79869, L=L, refine=TRUE, estimate_residual_variance=FALSE),
      warning=function(w){warn1<<-conditionMessage(w);invokeRestart("muffleWarning")})
    s2 <- withCallingHandlers(
      susie_rss(z=z2, R=ld, n=n2, L=L, refine=TRUE, estimate_residual_variance=FALSE),
      warning=function(w){warn2<<-conditionMessage(w);invokeRestart("muffleWarning")})
    conv <- (is.null(warn1) || !grepl("did not converge",warn1)) &&
            (is.null(warn2) || !grepl("did not converge",warn2))
    cs <- tryCatch(coloc.susie(s1,s2,p1=1e-4,p2=1e-4,p12=1e-5), error=function(e) NULL)
    h4s <- NA
    if (!is.null(cs)) {
      sm <- tryCatch(as.data.frame(cs$summary), error=function(e) NULL)
      if (!is.null(sm) && "PP.H4.abf" %in% names(sm)) h4s <- max(sm$PP.H4.abf, na.rm=TRUE)
    }
    res <- rbind(res, data.frame(gene=g, L=L, converged=conv,
      cs1=length(s1$sets$cs), cs2=length(s2$sets$cs), H4_susie=h4s))
    cat(g, L, conv, h4s, "\n")
  }
}
write.csv(res, file.path(base,"r72_susie_refine_results.csv"), row.names=FALSE)
# 汇总每基因是否存在任一收敛且可判定的配置
agg <- do.call(rbind, lapply(split(res, res$gene), function(o)
  data.frame(gene=o$gene[1],
             any_converged=any(o$converged),
             max_H4_susie=max(o$H4_susie, na.rm=TRUE),
             n_converged_L=sum(o$converged))))
write.csv(agg, file.path(base,"r72_susie_refine_agg.csv"), row.names=FALSE)
print(agg)
