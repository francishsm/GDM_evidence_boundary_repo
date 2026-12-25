#!/usr/bin/env Rscript
# R72e: 两样本 MVMR 排除母系 BMI 混杂 (兼容 GitHub 版 MVMR, ivw_mvmr 返回矩阵)
# 暴露1 = 发现阶段 GDM log-OR (11 lead), 暴露2 = Liu 2026 孕期BMI (GCST90837224)
# 结局 = (A) EGG 母系效应出生体重 (欧洲, 完全独立) ; (B) Liu 2026 中国出生体重 (祖先匹配, 与BMI同源需注明)
suppressPackageStartupMessages({library(MVMR); library(jsonlite)})
base <- "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"
d <- read.csv(file.path(base,"r72_lead_lookup.csv"), stringsAsFactors=FALSE)
meta <- fromJSON(file.path(base,"r72_lead_meta.json"))
get <- function(src) d[d$source==src & d$orient %in% c("OK","FLIP"),]
disc <- do.call(rbind, lapply(names(meta), function(rs){
  m <- meta[[rs]]; data.frame(rsid=rs, gene=m$gene, gdm_beta=m$disc_beta, gdm_se=m$disc_se)
}))

run_mvmr <- function(bmi_src, bw_src, label) {
  bmi <- get(bmi_src); bw <- get(bw_src)
  mm <- merge(merge(disc, bmi[,c("rsid","beta_aligned","se","orient")], by="rsid"),
              bw[,c("rsid","beta_aligned","se","orient")], by="rsid", suffixes=c("_bmi","_bw"))
  mm <- mm[order(mm$rsid),]
  if (nrow(mm) < 5) return(list(label=label, error="few_instruments", n=nrow(mm)))
  ri <- format_mvmr(BXGs=as.matrix(mm[,c("gdm_beta","beta_aligned_bmi")]),
                    BYG=mm$beta_aligned_bw,
                    seBXGs=as.matrix(mm[,c("gdm_se","se_bmi")]),
                    seBYG=mm$se_bw, RSID=mm$rsid)
  ivw <- suppressWarnings(ivw_mvmr(ri))
  st  <- suppressWarnings(strength_mvmr(ri))
  # 单变量 IVW (GDM -> BW)
  w <- 1/mm$se_bw^2
  u <- sum(w*mm$gdm_beta*mm$beta_aligned_bw)/sum(w*mm$gdm_beta^2)
  se_u <- sqrt(1/sum(w*mm$gdm_beta^2))
  # Cochran Q (MVMR residual heterogeneity)
  fit_b <- as.numeric(ivw[,1])
  resid <- mm$beta_aligned_bw - as.numeric(as.matrix(mm[,c("gdm_beta","beta_aligned_bmi")]) %*% fit_b)
  Q <- sum(resid^2 / mm$se_bw^2)
  list(label=label, n=nrow(mm), rsids=mm$rsid,
       mvmr_beta_GDM=as.numeric(ivw[1,"Estimate"]), mvmr_se_GDM=as.numeric(ivw[1,"Std. Error"]),
       mvmr_p_GDM=as.numeric(ivw[1,"Pr(>|t|)"]),
       mvmr_beta_BMI=as.numeric(ivw[2,"Estimate"]), mvmr_se_BMI=as.numeric(ivw[2,"Std. Error"]),
       mvmr_p_BMI=as.numeric(ivw[2,"Pr(>|t|)"]),
       Q=Q, Q_df=nrow(mm)-2, Q_p=1-pchisq(Q, nrow(mm)-2),
       cond_F_GDM=as.numeric(st[1]), cond_F_BMI=as.numeric(st[2]),
       uvmr_beta_GDM=u, uvmr_se_GDM=se_u,
       uvmr_p_GDM=2*pnorm(-abs(u/se_u)))
}

res <- list()
if (nrow(get("liu2026_BMI_in_pregnancy"))>0) {
  res$A_egg_maternal <- run_mvmr("liu2026_BMI_in_pregnancy","egg_maternal_BW","A: EGG maternal BW (EUR, independent)")
  res$B_liu_BW <- run_mvmr("liu2026_BMI_in_pregnancy","liu2026_BW","B: Liu Chinese BW (EAS, BMI-overlap caveat)")
}
write_json(res, file.path(base,"r72_mvmr_results.json"), auto_unbox=TRUE, pretty=TRUE, digits=NA)
print(res)
