suppressPackageStartupMessages(library(coloc))
set.seed(221222)
base <- '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
d <- read.table(file.path(base,'Z_common_snps.tsv'),header=TRUE)
n <- nrow(d)
gwas <- list(beta=d$bg,varbeta=d$vg,MAF=d$maf,type='cc',N=79869,s=12024/79869,snp=d$snp)

h4 <- function(be,ve,Nq,p12=1e-5){
  q <- list(beta=be,varbeta=ve,MAF=d$maf,type='quant',N=Nq,snp=d$snp)
  as.numeric(coloc.abf(gwas,q,p1=1e-4,p2=1e-4,p12=p12)$summary['PP.H4.abf'])
}

# ---- Precision matching refinement: per-SNP SE distribution matching ----
# Z used uniform N=102 for both. Here we rescale EUR per-SNP varbeta so its
# SE distribution matches EAS (median-SE ratio), a finer per-SNP precision match.
se_eas <- sqrt(d$ve_eas); se_eur <- sqrt(d$ve_eur)
scale <- median(se_eas)/median(se_eur)
ve_eur_m <- d$ve_eur * scale^2
cat(sprintf('median SE: EAS=%.4f EUR=%.4f per-SNP scale=%.4f\n',
            median(se_eas),median(se_eur),scale))

obs_eas <- h4(d$be_eas,d$ve_eas,102)
obs_eur_uniformN <- h4(d$be_eur,d$ve_eur,102)
obs_eur_matched <- h4(d$be_eur,ve_eur_m,102)
delta_obs <- obs_eas - obs_eur_matched
cat(sprintf('H4 EAS=%.4f EUR(uniform N102)=%.4f EUR(per-SNP matched)=%.4f\n',
            obs_eas,obs_eur_uniformN,obs_eur_matched))
cat(sprintf('Delta(EAS - per-SNP-matched EUR)=%.4f\n',delta_obs))

# ---- Two-sided label permutation on per-SNP-matched data ----
B <- 1000
diffs <- numeric(B)
for(b in 1:B){
  sw <- runif(n) < 0.5
  be1 <- ifelse(sw,d$be_eur,d$be_eas); ve1 <- ifelse(sw,ve_eur_m,d$ve_eas)
  be2 <- ifelse(sw,d$be_eas,d$be_eur); ve2 <- ifelse(sw,d$ve_eas,ve_eur_m)
  diffs[b] <- h4(be1,ve1,102) - h4(be2,ve2,102)
}
p_two <- (sum(abs(diffs)>=abs(delta_obs))+1)/(B+1)
p_one <- (sum(diffs>=delta_obs)+1)/(B+1)
cat(sprintf('Permutation B=%d: mean=%.4f sd=%.4f q025=%.4f q975=%.4f\n',
            B,mean(diffs),sd(diffs),quantile(diffs,0.025),quantile(diffs,0.975)))
cat(sprintf('Two-sided empirical P=%.4f  One-sided empirical P=%.4f\n',p_two,p_one))

out <- list(n=n,scale_se=scale,
  median_se_eas=median(se_eas),median_se_eur=median(se_eur),
  obs_eas=obs_eas,obs_eur_uniformN=obs_eur_uniformN,obs_eur_matched=obs_eur_matched,
  delta_obs=delta_obs,perm_mean=mean(diffs),perm_sd=sd(diffs),
  perm_q025=as.numeric(quantile(diffs,0.025)),perm_q975=as.numeric(quantile(diffs,0.975)),
  p_two=p_two,p_one=p_one,B=B,
  boundary='Per-SNP SE-distribution matching refines uniform-N matching; still not individual-level resampling (no individual genotypes). Label permutation randomizes ancestry tags only; cannot eliminate tissue-source/platform differences.')
saveRDS(out,file.path(base,'AD_precision_perm_res.rds'))
writeLines(as.character(diffs),file.path(base,'AD_precision_perm_diffs.txt'))
cat('saved AD_precision_perm_res.rds\n')
