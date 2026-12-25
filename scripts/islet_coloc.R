library(coloc)
files <- list.files("islet_aligned", pattern="\\.tsv$", full.names=TRUE)
res <- list()
for (f in files) {
  key <- sub("\\.tsv$", "", basename(f))
  parts <- strsplit(key, "_")[[1]]
  ds <- paste(parts[1:(length(parts)-1)], collapse="_")
  gene <- parts[length(parts)]
  d <- read.delim(f, stringsAsFactors=FALSE)
  if (nrow(d) < 30) next
  d <- d[!duplicated(d$rsid), ]
  d <- d[is.finite(d$gwas_beta) & is.finite(d$gwas_se) & is.finite(d$qtl_beta) & is.finite(d$qtl_se), ]
  if (nrow(d) < 30) next
  z1 <- d$gwas_beta/d$gwas_se
  z2 <- d$qtl_beta/d$qtl_se
  p1 <- 2*pnorm(-abs(z1)); p2 <- 2*pnorm(-abs(z2))
  p1[p1==0] <- 1e-300; p2[p2==0] <- 1e-300
  m1 <- pmin(d$gwas_eaf, 1-d$gwas_eaf)
  m2 <- pmin(d$qtl_maf, 1-d$qtl_maf)
  nq <- if (grepl("van_de_Bunt", ds)) 117 else if (grepl("PISA", ds)) 127 else 3301
  g <- list(snp=d$rsid, pvalues=p1, MAF=m1, type="cc", N=79869, s=12024/79869)
  q <- list(snp=d$rsid, pvalues=p2, MAF=m2, type="quant", N=nq)
  out <- coloc.abf(g, q, p1=1e-4, p2=1e-4, p12=1e-5)
  out2 <- coloc.abf(g, q, p1=1e-4, p2=1e-4, p12=1e-6)
  res[[length(res)+1]] <- data.frame(dataset=ds, gene=gene, n_snp=nrow(d),
    H1=out$summary["PP.H1.abf"], H2=out$summary["PP.H2.abf"],
    H3=out$summary["PP.H3.abf"], H4=out$summary["PP.H4.abf"],
    H4_strict=out2$summary["PP.H4.abf"], row.names=NULL)
  cat(ds, gene, nrow(d), "H4=", as.numeric(out$summary["PP.H4.abf"]), "\n")
}
df <- do.call(rbind, res)
write.csv(df, "islet_coloc_results.csv", row.names=FALSE)
print(df)
