suppressPackageStartupMessages({library(coloc); library(susieR)})
base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"
genes <- c("NUDT5","MYO5C","KCNJ11","GLIS3","CDKAL1")
res <- data.frame()
for (g in genes) {
  d <- read.delim(file.path(base, paste0("aligned4susie_",g,".tsv")))
  ld <- as.matrix(read.csv(file.path(base, paste0("ld_",g,".csv")), row.names=1))
  stopifnot(all(rownames(ld)==d$snp))
  # symmetrise & regularise minimally
  ld <- (ld + t(ld))/2; diag(ld) <- 1
  z1 <- d$gwas_beta/d$gwas_se; z2 <- d$eqtl_z
  ds1 <- list(snp=d$snp, pvalues=pmax(d$gwas_p,1e-300), MAF=d$gwas_eaf, type="cc", N=79869, s=12024/79869)
  ds2 <- list(snp=d$snp, pvalues=pmax(d$eqtl_p,1e-300), MAF=d$gwas_eaf, type="quant", N=median(d$eqtl_n,na.rm=TRUE))
  c0 <- coloc.abf(ds1,ds2,p1=1e-4,p2=1e-4,p12=1e-5)
  h4std <- as.numeric(c0$summary["PP.H4.abf"]); h3std <- as.numeric(c0$summary["PP.H3.abf"])
  bf43 <- as.numeric(c0$summary["BF4/BF3"])
  for (L in c(1,2,3)) {
    w1 <- NULL; w2 <- NULL
    s1 <- withCallingHandlers(tryCatch(susie_rss(z=z1,R=ld,n=79869,L=L,check_R=FALSE),error=function(e)NULL),
        warning=function(w){w1<<-conditionMessage(w);invokeRestart("muffleWarning")})
    s2 <- withCallingHandlers(tryCatch(susie_rss(z=z2,R=ld,n=median(d$eqtl_n,na.rm=TRUE),L=L,check_R=FALSE),error=function(e)NULL),
        warning=function(w){w2<<-conditionMessage(w);invokeRestart("muffleWarning")})
    conv <- !is.null(s1) && !is.null(s2) &&
            (is.null(w1)||!grepl("did not converge",w1)) && (is.null(w2)||!grepl("did not converge",w2))
    h4s <- NA; ncs1 <- 0; ncs2 <- 0; maxp1 <- NA; maxp2 <- NA
    if (!is.null(s1) && !is.null(s2)) {
      ncs1 <- length(s1$sets$cs); ncs2 <- length(s2$sets$cs)
      maxp1 <- max(s1$pip); maxp2 <- max(s2$pip)
      cs <- tryCatch(coloc.susie(s1,s2,p1=1e-4,p2=1e-4,p12=1e-5),error=function(e)NULL)
      if (!is.null(cs)) {
        sm <- tryCatch(as.data.frame(cs$summary),error=function(e)NULL)
        if (!is.null(sm) && "PP.H4.abf" %in% names(sm)) h4s <- sm$PP.H4.abf[1]
      }
    }
    res <- rbind(res, data.frame(gene=g,L=L,n_snp=nrow(d),converged=conv,
      cs1=ncs1,cs2=ncs2,maxpip1=maxp1,maxpip2=maxp2,
      H4_susie=h4s,H4_abf=h4std,H3_abf=h3std,BF4_BF3=bf43))
  }
  cat(g,"done\n")
}
out <- "/workspace/GDM_evidence_boundary_repo/results/r93_susie_recheck.csv"
write.csv(res,out,row.names=FALSE)
print(res,row.names=FALSE)
