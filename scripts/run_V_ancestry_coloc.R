suppressPackageStartupMessages(library(coloc))
base <- '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
run <- function(tag){
  d <- read.table(file.path(base,paste0('coloc_V_',tag,'_50kb.tsv')),header=TRUE)
  nq <- as.integer(median(d$n))
  mk  <- list(beta=d$beta_g,varbeta=d$var_g,MAF=d$MAF,type='cc',N=79869,s=12024/79869,snp=d$snp)
  mk2 <- list(beta=d$beta_e,varbeta=d$var_e,MAF=d$MAF,type='quant',N=nq,snp=d$snp)
  h <- list()
  for(p12 in c(1e-5,1e-6)){
    r <- coloc.abf(mk,mk2,p1=1e-4,p2=1e-4,p12=p12)
    key <- if(p12==1e-5) 'p12e5' else 'p12e6'
    h[[key]] <- c(H1=as.numeric(r$summary['PP.H1.abf']),H2=as.numeric(r$summary['PP.H2.abf']),
                  H3=as.numeric(r$summary['PP.H3.abf']),H4=as.numeric(r$summary['PP.H4.abf']))
  }
  cat(sprintf('%s n=%d qtl_n=%d | H4(1e-5)=%.4f H4(1e-6)=%.4f\n',tag,nrow(d),nq,h$p12e5['H4'],h$p12e6['H4']))
  list(n=nrow(d),qtl_n=nq,H=h)
}
res <- list(EAS=run('EAS'),EUR=run('EUR'))
saveRDS(res,file.path(base,'V_ancestry_coloc_res.rds'))
