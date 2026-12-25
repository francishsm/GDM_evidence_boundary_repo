#!/usr/bin/env Rscript
# R72a: 阴性 coloc 功效界定 (minimum detectable effect via Monte Carlo under H4)
# 对每个基因: 在真实 LD/MAF/样本量下, 模拟"存在共享因果变异"的数据,
# 网格扫描 GDM 侧效应量 theta, 估计 P(PP4>0.8), 报告 80% 功效所需最小效应。
suppressPackageStartupMessages({library(coloc)})
base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"
genes <- c("NUDT5","MYO5C","KCNJ11","GLIS3","CDKAL1")
set.seed(20261225)
out <- data.frame()
reps <- 200
for (g in genes) {
  ldf <- file.path(base, paste0("ld_",g,".csv"))
  af  <- file.path(base, paste0("aligned4susie_",g,".tsv"))
  if (!file.exists(ldf) || !file.exists(af)) next
  d  <- read.delim(af); ld <- as.matrix(read.csv(ldf, row.names=1))
  n1 <- 79869; s1 <- 12024/n1
  n2 <- median(d$eqtl_n, na.rm=TRUE)
  maf <- pmin(d$gwas_eaf, 1-d$gwas_eaf)
  k <- which.max(abs(d$eqtl_z))            # 用 eQTL 侧最强变异作为共享因果位
  if (length(k)==0 || is.na(k)) next
  sd1 <- 1/sqrt(2*n1*s1*(1-s1)*maf[k])     # cc log-OR se 近似
  sd2 <- 1/(abs(d$eqtl_z[k]) * sd1) * 0 + 1/sqrt(n2) * 1/sqrt(2*maf[k]*(1-maf[k])) # quant beta se
  # theta 网格: 以 log-OR 尺度
  thetas <- c(0.01,0.02,0.03,0.05,0.075,0.10,0.15,0.20,0.30)
  phi <- 0.08
  for (th in thetas) {
    cnt <- 0
    for (r in seq_len(reps)) {
      Lch <- t(chol(ld)); nvar <- nrow(ld)
      u1 <- rnorm(nvar); u2 <- rnorm(nvar)   # LD 相关噪声
      z1 <- as.numeric(ld[k,]) * th/sd1 + as.numeric(Lch %*% u1)
      z2 <- as.numeric(ld[k,]) * phi/(1/sqrt(n2*2*maf[k]*(1-maf[k]))) + as.numeric(Lch %*% u2)
      ds1 <- list(snp=d$snp, pvalues=pmax(pnorm(-abs(z1))*2,1e-300), MAF=maf, type="cc", N=n1, s=s1)
      ds2 <- list(snp=d$snp, pvalues=pmax(pnorm(-abs(z2))*2,1e-300), MAF=maf, type="quant", N=n2)
      c0 <- coloc.abf(ds1, ds2, p1=1e-4, p2=1e-4, p12=1e-5)
      if (as.numeric(c0$summary["PP.H4.abf"]) > 0.8) cnt <- cnt + 1
    }
    out <- rbind(out, data.frame(gene=g, theta=th, n2=n2, maf_causal=maf[k],
                                 power=cnt/reps, reps=reps))
    cat(g, th, cnt/reps, "\n")
  }
}
write.csv(out, file.path(base, "r72_power_bounds_raw.csv"), row.names=FALSE)
# 汇总: 每基因达到 80% 功效的最小 theta (线性插值)
summ <- data.frame()
for (g in unique(out$gene)) {
  o <- out[out$gene==g,][order(out$theta[out$gene==g]),]
  pw <- o$power
  hit <- which(pw >= 0.8)
  mde <- if (length(hit)) o$theta[min(hit)] else NA
  summ <- rbind(summ, data.frame(gene=g, min_theta_80pct=mde,
                                 or_per_allele=ifelse(is.na(mde), NA, exp(mde)),
                                 n2=o$n2[1], maf_causal=o$maf_causal[1],
                                 note=ifelse(is.na(mde), "grid_max未达80%", "")))
}
write.csv(summ, file.path(base, "r72_power_bounds_summary.csv"), row.names=FALSE)
print(summ)
