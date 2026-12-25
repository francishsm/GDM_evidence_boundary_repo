library(coloc, quietly=TRUE)
options(warn=1)
# 11 lead 变异（rsID, chr(hg38), pos(hg38), 目标基因, Ensembl）
leads <- data.frame(
  gene=c("GLIS3","PAX4","SLC30A8","KCNJ11","MTNR1B","DGKB","CDKAL1","PCSK1","FOXA2","NUDT5","MYO5C"),
  rsid=c("rs10758593","rs2233580","rs35859536","rs4148646","rs10466351","rs10487796","rs9348441","rs2882298","rs6113722","rs10795945","rs149336329"),
  chr=c(9,7,8,11,11,7,6,5,20,10,15),
  pos=c(4292083,127613496,117179236,17393643,92964815,15023805,20680447,96391471,22576461,12260608,52295543),
  ensg=c("ENSG00000106692","ENSG00000106605","ENSG00000139515","ENSG00000121552","ENSG00000110080","ENSG00000106541","ENSG00000145920","ENSG00000115275","ENSG00000125798","ENSG00000165699","ENSG00000106415"),
  stringsAsFactors=FALSE
)
cat("Loading GWAS (GCST90566419 GDM, hg38)...\n")
gwas <- read.delim("gwas/GCST90566419.tsv.gz", stringsAsFactors=FALSE)
cat("GWAS rows:", nrow(gwas), "\n")
# GWAS MAF: effect_allele_frequency, 统一到 minor
gwas$maf <- pmin(gwas$effect_allele_frequency, 1-gwas$effect_allele_frequency)
cat("Loading eQTLGen AF (rsID->MAF)...\n")
af <- read.delim("eqtl/eqtlgen_af.txt.gz", stringsAsFactors=FALSE)
cat("AF cols:", paste(head(names(af),8),collapse=","), "rows:", nrow(af), "\n")

# AF: AlleleB_all -> MAF
names(af)[names(af)=="AlleleB_all"] <- "afb"
af$maf <- pmin(af$afb, 1-af$afb)
af_map <- af[,c("SNP","maf")]
names(af_map)[1] <- "rsid"
cat("Loading eQTLGen cis-eQTL (hg19)...\n")
eqtl <- read.delim("eqtl/eqtlgen_cis.txt.gz", stringsAsFactors=FALSE)
cat("eQTL rows:", nrow(eqtl), "\n")

WINDOW <- 100000  # ±100kb
results <- data.frame()
for (i in seq_len(nrow(leads))) {
  L <- leads[i,]
  # GWAS region by rsID: 用坐标(hg38)±100kb
  g <- gwas[gwas$chromosome==L$chr & abs(gwas$base_pair_location-L$pos)<=WINDOW, ]
  # eQTL: 目标基因的全部cis-eQTL (hg19位置±100kb of TSS approx by SNPPos near lead)
  # eQTLGen SNPPos是hg19, lead是hg38; 用基因Symbol匹配基因, 再用SNPPos与该基因的eQTL区域
  e <- eqtl[eqtl$Gene==L$ensg, ]
  if (nrow(e)==0) e <- eqtl[eqtl$GeneSymbol==L$gene, ]
  if (nrow(g)<20 || nrow(e)<20) {
    cat(L$gene, ": insufficient SNPs (g=",nrow(g)," e=",nrow(e),") -> skip\n",sep="")
    results <- rbind(results, data.frame(gene=L$gene, n_gwas=nrow(g), n_eqtl=nrow(e),
                                          H4=NA, H3=NA, pp_H4=NA, n_snp=NA))
    next
  }
  # 按rsID对齐
  common <- intersect(g$rs_id, e$SNP)
  g2 <- g[match(common,g$rs_id),]
  e2 <- e[match(common,e$SNP),]
  # 去NA
  ok <- !is.na(g2$p_value) & !is.na(e2$Pvalue) & g2$p_value>0 & e2$Pvalue>0
  g2<-g2[ok,]; e2<-e2[ok,]
  e2$Pvalue <- pmax(e2$Pvalue, 1e-300)
  if (nrow(g2)<20) {
    cat(L$gene, ": <20 aligned SNPs -> skip\n",sep="")
    results <- rbind(results, data.frame(gene=L$gene, n_gwas=nrow(g), n_eqtl=nrow(e),
                                          H4=NA,H3=NA,pp_H4=NA,n_snp=nrow(g2)))
    next
  }
  # MAF from AF
  gmaf <- g2$maf
  emaf <- af_map$maf[match(g2$rs_id, af_map$rsid)]
  good <- !is.na(gmaf)&!is.na(emaf)&gmaf>0&gmaf<1&emaf>0&emaf<1
  g2<-g2[good,]; e2<-e2[good,]; gmaf<-gmaf[good]; emaf<-emaf[good]
  if (nrow(g2)<20) next
  # 统一用 pvalues+MAF 模式（GDM为log(OR)、eQTLGen为线性beta，尺度不同，用p更稳健）
  # GWAS pvalue: 文件中为 p_value 列
  ds1 <- list(snp=g2$rs_id, pvalues=g2$p_value, MAF=gmaf,
              type="cc", N=79869, s=12024/79869)
  ds2 <- list(snp=e2$SNP, pvalues=e2$Pvalue, MAF=emaf, type="quant", N=31000)
  res <- tryCatch(coloc.abf(ds1,ds2,p1=1e-4,p2=1e-4,p12=1e-5), error=function(err){cat("ERR",L$gene,conditionMessage(err),"\n");NULL})
  if (!is.null(res)) {
    cat(sprintf("%-8s SNPs=%d H4=%.4f H3=%.4f PP.H4=%.4f\n", L$gene, nrow(g2), res$H4, res$H3, res$summary$PP.H4.abf))
    results <- rbind(results, data.frame(gene=L$gene, n_gwas=nrow(g), n_eqtl=nrow(e),
                                          H4=res$H4, H3=res$H3, pp_H4=res$summary$PP.H4.abf, n_snp=nrow(g2)))
  }
}
write.csv(results, "ortho_coloc_results.csv", row.names=FALSE)
cat("\nSaved ortho_coloc_results.csv\n")
