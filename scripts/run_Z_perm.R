suppressPackageStartupMessages(library(coloc))
set.seed(221222)
base <- '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
d <- read.table(file.path(base,'Z_common_snps.tsv'),header=TRUE)
n <- nrow(d)
gwas <- list(beta=d$bg,varbeta=d$vg,MAF=d$maf,type='cc',N=79869,s=12024/79869,snp=d$snp)
# 观测H4: 两侧各自QTL, 同N=102(精度匹配到相同N) 与 各自N
h4 <- function(be,ve,Nq,p12=1e-5){
  q <- list(beta=be,varbeta=ve,MAF=d$maf,type='quant',N=Nq,snp=d$snp)
  as.numeric(coloc.abf(gwas,q,p1=1e-4,p2=1e-4,p12=p12)$summary['PP.H4.abf'])
}
cat('=== 观测 H4 (151交集SNP) ===\n')
obs_eas <- h4(d$be_eas,d$ve_eas,102)
obs_eur <- h4(d$be_eur,d$ve_eur,102)
obs_eur149 <- h4(d$be_eur,d$ve_eur,149)
cat(sprintf('EAS(N=102)=%.4f EUR(N=102)=%.4f EUR(N=149)=%.4f\n',obs_eas,obs_eur,obs_eur149))
cat(sprintf('Δ H4 (EAS-EUR, matched N=102) = %.4f\n',obs_eas-obs_eur))
# 精度匹配敏感性: EUR SE 膨胀 sqrt(149/102) 模拟降到 n=102
fac <- sqrt(149/102)
obs_eur_infl <- h4(d$be_eur,d$ve_eur*fac^2,102)
cat(sprintf('EUR SE-inflated to n=102 equiv: H4=%.4f\n',obs_eur_infl))
# 置换检验: 每个SNP以0.5概率交换 EAS/EUR 的QTL beta+var(标签置换), 151 SNP
B <- 500
diffs <- numeric(B)
for(b in 1:B){
  swap <- runif(n)<0.5
  be1 <- ifelse(swap,d$be_eur,d$be_eas); ve1 <- ifelse(swap,d$ve_eur,d$ve_eas)
  be2 <- ifelse(swap,d$be_eas,d$be_eur); ve2 <- ifelse(swap,d$ve_eas,d$ve_eur)
  diffs[b] <- h4(be1,ve1,102) - h4(be2,ve2,102)
  if(b%%100==0) cat('  perm',b,'\n')
}
p_emp <- (sum(abs(diffs)>=abs(obs_eas-obs_eur))+1)/(B+1)
cat(sprintf('=== 置换检验 B=%d: 观测Δ=%.4f, 置换Δ均值=%.4f, 95%%范围=[%.4f,%.4f], 经验P=%.4f\n',
  B,obs_eas-obs_eur,mean(diffs),quantile(diffs,0.025),quantile(diffs,0.975),p_emp))
# 保存
out <- list(n=n,obs_eas=obs_eas,obs_eur_N102=obs_eur,obs_eur_N149=obs_eur149,
  obs_eur_inflated=obs_eur_infl,delta_obs=obs_eas-obs_eur,
  perm_mean=mean(diffs),perm_q025=as.numeric(quantile(diffs,0.025)),
  perm_q975=as.numeric(quantile(diffs,0.975)),p_emp=p_emp,B=B)
writeLines(as.character(diffs),file.path(base,'Z_perm_diffs.txt'))
saveRDS(out,file.path(base,'Z_perm_res.rds'))
writeLines(sprintf('%s=%.6f',names(out),unlist(out)),file.path(base,'Z_perm_summary.txt'))
