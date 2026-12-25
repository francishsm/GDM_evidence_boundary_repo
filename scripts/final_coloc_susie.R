suppressPackageStartupMessages({library(coloc); library(susieR)})
base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"
genes <- c("NUDT5","MYO5C","KCNJ11","GLIS3","CDKAL1")
res <- data.frame()
for (g in genes) {
  ldf <- file.path(base, paste0("ld_",g,".csv"))
  af <- file.path(base, paste0("aligned4susie_",g,".tsv"))
  if (!file.exists(ldf) || !file.exists(af)) { cat(g,": missing LD/aligned, skip\n"); next }
  d <- read.delim(af); ld <- as.matrix(read.csv(ldf, row.names=1))
  stopifnot(all(rownames(ld) == d$snp))
  z1 <- d$gwas_beta/d$gwas_se; z2 <- d$eqtl_z
  ds1 <- list(snp=d$snp,pvalues=pmax(d$gwas_p,1e-300),MAF=d$gwas_eaf,type="cc",N=79869,s=12024/79869)
  ds2 <- list(snp=d$snp,pvalues=pmax(d$eqtl_p,1e-300),MAF=d$gwas_eaf,type="quant",N=median(d$eqtl_n,na.rm=TRUE))
  c0 <- coloc.abf(ds1,ds2,p1=1e-4,p2=1e-4,p12=1e-5)
  h4std <- as.numeric(c0$summary["PP.H4.abf"])
  for (L in c(3,5,10)) {
    warn1 <- NULL; warn2 <- NULL
    s1 <- withCallingHandlers(susie_rss(z=z1,R=ld,n=79869,L=L), warning=function(w){warn1<<-conditionMessage(w);invokeRestart("muffleWarning")})
    s2 <- withCallingHandlers(susie_rss(z=z2,R=ld,n=median(d$eqtl_n,na.rm=TRUE),L=L), warning=function(w){warn2<<-conditionMessage(w);invokeRestart("muffleWarning")})
    conv <- (is.null(warn1) || !grepl("did not converge",warn1)) && (is.null(warn2) || !grepl("did not converge",warn2))
    cs <- tryCatch(coloc.susie(s1,s2,p1=1e-4,p2=1e-4,p12=1e-5), error=function(e) NULL)
    if (!is.null(cs)) {
      sm <- tryCatch(as.data.frame(cs$summary), error=function(e) NULL)
      h4s <- if (!is.null(sm) && "PP.H4.abf" %in% names(sm)) sm$PP.H4.abf[1] else NA
    } else h4s <- NA
    res <- rbind(res, data.frame(gene=g, L=L, n_snp=nrow(d), converged=conv,
      cs1=length(s1$sets$cs), cs2=length(s2$sets$cs),
      maxpip1=max(s1$pip), maxpip2=max(s2$pip), H4_susie=h4s, H4_std=h4std))
  }
  cat(g,"done\n")
}
write.csv(res, file.path(base,"coloc_susie_results.csv"), row.names=FALSE)
print(res[,c("gene","L","converged","cs1","cs2","H4_susie","H4_std")], row.names=FALSE)
