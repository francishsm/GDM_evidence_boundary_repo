#!/usr/bin/env python3
"""R22: Run coloc.abf via Rscript on per-lead TSVs; main p12=1e-5 (manuscript convention), sensitivity p12=1e-6."""
import json, os, subprocess, sys

OUT = "/tmp/r22"
meta = json.load(open(f"{OUT}/meta.json"))

r_lines = ['suppressMessages(library(coloc))', 'res <- list()', 'i <- 0']
for m in meta:
    if m['n_common'] < 50:
        continue
    f = m['file']
    tag = m['tag']; lead = m['lead']; gene = m['gene']
    r_lines.append(f"""
d <- read.delim("{f}", stringsAsFactors=FALSE)
if (nrow(d) >= 50) {{
  A <- list(snp=d$rsid, beta=d$gu_beta, varbeta=d$gu_se^2, N=d$gu_n, MAF=d$gu_eaf, type="cc", s=0.150608)
  B <- list(snp=d$rsid, beta=d$ma_beta, varbeta=d$ma_se^2, N=d$ma_n, MAF=d$ma_eaf, type="quant")
  r1 <- coloc.abf(A, B, p1=1e-4, p2=1e-4, p12=1e-5)
  r2 <- coloc.abf(A, B, p1=1e-4, p2=1e-4, p12=1e-6)
  i <- i + 1
  res[[i]] <- list(lead="{lead}", gene="{gene}", tag="{tag}", nsnps=nrow(d),
    H1=r1$summary[["PP.H0.abf"]], H2=r1$summary[["PP.H1.abf"]], H3=r1$summary[["PP.H2.abf"]], H4=r1$summary[["PP.H4.abf"]],
    H4_p12e6=r2$summary[["PP.H4.abf"]])
}}""")
r_lines.append('jsonlite::toJSON(res, auto_unbox=TRUE, digits=6)' if False else '')
# jsonlite may be missing; emit RDS-free CSV instead
r_lines = r_lines[:-1] if r_lines[-1] == '' else r_lines
r_lines.append("""
do.call(rbind, lapply(res, function(x) data.frame(
  lead=x$lead, gene=x$gene, tag=x$tag, nsnps=x$nsnps,
  H1=x$H1, H2=x$H2, H3=x$H3, H4=x$H4, H4_p12e6=x$H4_p12e6)))
write.csv(do.call(rbind, lapply(res, function(x) data.frame(
  lead=x$lead, gene=x$gene, tag=x$tag, nsnps=x$nsnps,
  H1=x$H1, H2=x$H2, H3=x$H3, H4=x$H4, H4_p12e6=x$H4_p12e6))), "/tmp/r22/coloc_results.csv", row.names=FALSE)
""")

script = f"{OUT}/run_coloc.R"
open(script, 'w').write('\n'.join(r_lines))
print("running coloc...")
p = subprocess.run(['Rscript', script], capture_output=True, text=True, timeout=1800)
print(p.stdout[-3000:])
if p.returncode != 0:
    print("STDERR:", p.stderr[-3000:]); sys.exit(1)

rows = [l.split(',') for l in open(f"{OUT}/coloc_results.csv").read().strip().split('\n')]
hdr = rows[0]
out = []
for r in rows[1:]:
    rec = dict(zip(hdr, r))
    rec['nsnps'] = int(rec['nsnps'])
    for k in ('H1','H2','H3','H4','H4_p12e6'):
        rec[k] = float(rec[k])
    out.append(rec)
res = {
  "method": "coloc.abf per lead region (+/-500kb, position-intersected SNPs after GRCh38->GRCh37 liftOver of Gu2025 full sumstats; allele-aligned, MAF 1-99% filter). Gu2025 GDM: type=cc, n=79,869, s=12,024/79,869; EGG placental weight: type=quant (maternal n=61,228 / fetal n=65,405). Main p12=1e-5 (manuscript convention); sensitivity p12=1e-6. Descriptive orthogonality, NOT independent replication; European-ancestry placental data -> hypothesis-generating.",
  "results": sorted(out, key=lambda x: -x['H4']),
}
json.dump(res, open('/workspace/GDM_evidence_boundary_repo/results/R22_placental_coloc.json', 'w'), indent=1)
print("saved R22_placental_coloc.json")
for r in res['results'][:12]:
    print(f"{r['gene']:8s} {r['tag']:8s} nsnps={r['nsnps']:5d} H4={r['H4']:.3f} (p12e-6: {r['H4_p12e6']:.3f})")
