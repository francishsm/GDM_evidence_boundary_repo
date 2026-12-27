suppressPackageStartupMessages({library(coloc)})
ART <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"
prep <- function(file, gene) {
  d <- read.delim(file)
  gr <- file.path(ART,"gwas_regions",paste0(gene,".tsv"))
  if (!file.exists(gr)) return(NULL)
  g <- read.delim(gr)
  d$pos <- g$pos[match(d$snp, g$rsid)]
  ok <- !is.na(d$pos) & !duplicated(d$snp) & !is.na(d$gwas_eaf) & d$gwas_eaf>0 & d$gwas_eaf<1 & !is.na(d$gwas_p) & !is.na(d$eqtl_p) & !is.na(d$eqtl_n)
  d <- d[ok,]
  if (nrow(d) < 50) return(NULL)
  d
}
runpair <- function(d, label) {
  lead <- d[which.min(d$gwas_p),]
  W <- d[abs(d$pos - lead$pos) <= 5e4,]
  if (nrow(W) < 30 || nrow(W) >= nrow(d)) return(NULL)
  n2n <- median(d$eqtl_n, na.rm=TRUE)
  f <- function(dd) {
    ds1 <- list(snp=dd$snp, pvalues=pmax(dd$gwas_p,1e-300), MAF=dd$gwas_eaf, type="cc", N=79869, s=12024/79869)
    ds2 <- list(snp=dd$snp, pvalues=pmax(dd$eqtl_p,1e-300), MAF=dd$gwas_eaf, type="quant", N=n2n)
    c0 <- suppressWarnings(coloc.abf(ds1, ds2, p1=1e-4, p2=1e-4, p12=1e-5))
    as.numeric(c0$summary["PP.H4.abf"])
  }
  h4full <- f(d); h4w <- f(W)
  pq_peak_in <- abs(d[which.min(d$eqtl_p),"pos"] - lead$pos) <= 5e4
  data.frame(panel=label, n_full=nrow(d), n_w4=nrow(W),
             gdm_lead=lead$snp, gdm_lead_p=lead$gwas_p, sep_kb=round(abs(d[which.min(d$eqtl_p),"pos"]-lead$pos)/1e3,1),
             pqtl_peak_inside_W4=pq_peak_in,
             H4_full=round(h4full,4), H4_w4=round(h4w,4),
             ratio=round(h4w/max(h4full,1e-4),2))
}
targets <- list()
for (g in c("NUDT5","MYO5C","KCNJ11","GLIS3","CDKAL1")) {
  for (pfx in c("aligned4susie_","aligned2_","aligned4_")) {
    f <- file.path(ART, paste0(pfx,g,".tsv"))
    if (file.exists(f)) targets[[paste0(g,"_",pfx)]] <- list(file=f, gene=g)
  }
}
out <- data.frame()
for (nm in names(targets)) {
  d <- prep(targets[[nm]]$file, targets[[nm]]$gene)
  if (is.null(d)) { cat(nm,"skip (prep)\n"); next }
  r <- try(runpair(d, nm), silent=TRUE)
  if (inherits(r,"try-error")) { cat(nm,"ERR:",conditionMessage(attr(r,"condition")),"\n"); next }
  if (is.null(r)) { cat(nm,"skip (window)\n"); next }
  out <- rbind(out, r); print(r)
}
write.csv(out, file.path(ART,"r103_multilocus_leadcentred.csv"), row.names=FALSE)
cat("\npanels with H4_w4>0.8 & H4_full<0.8 (selection-driven inflation on real data):",
    sum(out$H4_w4>0.8 & out$H4_full<0.8), "of", nrow(out), "\n")
