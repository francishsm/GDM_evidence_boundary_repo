suppressPackageStartupMessages({library(coloc); library(susieR)})
base <- getwd()
genes <- c("NUDT5","MYO5C","KCNJ11","GLIS3","CDKAL1")
res <- data.frame()
sign_tab <- data.frame()
for (g in genes) {
  ldf <- file.path(base, paste0("ld_",g,".csv"))
  af  <- file.path(base, paste0("aligned2_",g,".tsv"))
  d <- read.delim(af); ld <- as.matrix(read.csv(ldf, row.names=1))
  # 只保留 LD 矩阵内的 SNP
  d <- d[d$snp %in% rownames(ld), ]; d <- d[!duplicated(d$snp),]
  ld <- ld[d$snp, d$snp]
  # 修复后符号一致性
  z1 <- d$gwas_beta/d$gwas_se; z2 <- d$eqtl_z
  conc <- mean(sign(z1)==sign(z2))
  sign_tab <- rbind(sign_tab, data.frame(gene=g, n=nrow(d), sign_concordance=round(conc,3),
                                         flip_rate=round(mean(d$flip==-1),3)))
  # 用等位匹配的 MAF
  ds1 <- list(snp=d$snp, pvalues=pmax(d$gwas_p,1e-300), MAF=d$maf, type="cc", N=79869, s=12024/79869)
  ds2 <- list(snp=d$snp, pvalues=pmax(d$eqtl_p,1e-300), MAF=d$maf, type="quant",
              N=median(d$eqtl_n,na.rm=TRUE))
  c0 <- coloc.abf(ds1, ds2, p1=1e-4, p2=1e-4, p12=1e-5)
  h4std <- as.numeric(c0$summary["PP.H4.abf"])
  for (L in c(3,5,10)) {
    warn1<-NULL; warn2<-NULL
    s1 <- withCallingHandlers(susie_rss(z=z1, R=ld, n=79869, L=L),
           warning=function(w){warn1<<-conditionMessage(w); invokeRestart("muffleWarning")})
    s2 <- withCallingHandlers(susie_rss(z=z2, R=ld, n=median(d$eqtl_n,na.rm=TRUE), L=L),
           warning=function(w){warn2<<-conditionMessage(w); invokeRestart("muffleWarning")})
    conv1 <- is.null(warn1)||!grepl("did not converge",warn1)
    conv2 <- is.null(warn2)||!grepl("did not converge",warn2)
    conv <- conv1&&conv2
    cs <- tryCatch(coloc.susie(s1,s2,p1=1e-4,p2=1e-4,p12=1e-5), error=function(e) NULL)
    h4s <- NA; ncs <- NA
    if (!is.null(cs)) {
      sm <- tryCatch(cs$summary, error=function(e) NULL)
      if (!is.null(sm)) {
        sm <- as.data.frame(sm)
        if ("PP.H4.abf" %in% names(sm)) h4s <- max(sm$PP.H4.abf)
        ncs <- ncol(cs$summary)-1
      }
    }
    res <- rbind(res, data.frame(gene=g, L=L, n_snp=nrow(d), converged=conv,
      cs1=length(s1$sets$cs), cs2=length(s2$sets$cs), ncs_abf=ncs,
      maxpip1=round(max(s1$pip),3), maxpip2=round(max(s2$pip),3),
      H4_susie=h4s, H4_std=round(h4std,4)))
  }
  cat(g, "done\n")
}
cat("\n=== 符号一致性（修复后）===\n"); print(sign_tab, row.names=FALSE)
cat("\n=== 修复后 coloc-SuSiE ===\n")
print(res, row.names=FALSE)
write.csv(res, file.path(base,"r64c_susie_fixed_results.csv"), row.names=FALSE)
write.csv(sign_tab, file.path(base,"r64c_sign_concordance.csv"), row.names=FALSE)
