# -*- coding: utf-8 -*-
"""R13: GoDMC whole-blood cis-mQTL vs Gu2025 GDM regional coloc (best-CpG approximation).
Reports prior-independent BF4/BF3 and PP.H4 at p12=1e-5 / 1e-6.
Strictly labelled as best-CpG approximate mQTL coloc, NOT placenta.
"""
import gzip, json, math, os, subprocess, time, urllib.request

BASE = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r13"
EXP = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion"
REPO = "/workspace/GDM_evidence_boundary_repo"
LEADS = json.load(open(f"{REPO}/results/R12_gendip_replication.json"))["leads"]
WIN = 20000


def get(url, retries=3):
    for k in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return json.loads(r.read().decode())
        except Exception:
            if k == retries - 1:
                return {}
            time.sleep(1 * (k + 1))


def extract_gu():
    by_chrom = {}
    for l in LEADS:
        by_chrom.setdefault(str(l["chr"]), []).append(l)
    reg = {l["gene"]: {} for l in LEADS}
    with gzip.open(f"{EXP}/GCST90566419_full.tsv.gz", "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            p = line.rstrip("\n").split("\t")
            ch = str(p[ix["chromosome"]]).replace("chr", "")
            if ch not in by_chrom:
                continue
            try:
                pos = int(p[ix["base_pair_location"]])
            except ValueError:
                continue
            for l in by_chrom[ch]:
                if abs(pos - int(l["pos"])) <= WIN:
                    try:
                        reg[l["gene"]][pos] = dict(rs=p[ix["rs_id"]], pos=pos, beta=float(p[ix["beta"]]),
                            var=float(p[ix["standard_error"]])**2, eaf=float(p[ix["effect_allele_frequency"]]),
                            p=float(p[ix["p_value"]]))
                    except ValueError:
                        pass
    return reg


def main():
    gu = extract_gu()
    print("gu extracted", {k: len(v) for k, v in gu.items()}, flush=True)
    out = {"question": "Do GDM loci colocalize with independent whole-blood cis-mQTL (GoDMC, best-CpG approximation)?",
           "window_bp": WIN, "tissue": "whole blood", "method": "coloc.abf pvals mode; mQTL pvals = best (minimum) p-value across CpGs per SNP; prior-independent BF4/BF3 also reported",
           "leads": []}
    lines = []
    for l in LEADS:
        g, rs, ch, pos = l["gene"], l["rsid"], str(l["chr"]), int(l["pos"])
        a = get(f"http://api.godmc.org.uk/v0.1/assoc_meta/range/snp/{ch}:{pos-WIN}-{pos+WIN}")
        if isinstance(a, dict):
            a = a.get("assoc_meta", [])
        best = {}
        for rec in a:
            s = rec.get("snp", "")  # chrN:pos:SNP
            try:
                ppos = int(s.split(":")[1])
            except (IndexError, ValueError):
                continue
            pv = rec.get("pval")
            if pv is None:
                continue
            pv = float(pv)
            if pv <= 0:
                pv = 1e-300
            cur = best.get(ppos)
            if cur is None or pv < cur["p"]:
                best[ppos] = dict(p=pv, cpg=rec.get("cpg"), beta=rec.get("beta_a1"),
                                  a1=rec.get("a1"), se=rec.get("se"), n=rec.get("samplesize"),
                                  rsid=rec.get("rsid"))
        common = sorted(set(gu[g].keys()) & set(best.keys()))
        print(g, "godmc", len(a), "snps", len(best), "common", len(common), flush=True)
        row = dict(gene=g, rsid=rs, chr=ch, pos=pos, n_godmc=len(a), n_common=len(common),
                   lead_mqtl=best.get(pos), h4_p12e5=None, h4_p12e6=None, bf4_bf3=None)
        if len(common) >= 30:
            lines.append((g, common, gu[g], best))
        out["leads"].append(row)
    # write R input
    for g, common, g1, g2 in lines:
        with open(f"{BASE}/R13_godmc_coloc_{g}.tsv", "w") as f:
            f.write("snp\tlog10p_gwas\tlog10p_mqtl\tMAF\tvar_gwas\n")
            for s in common:
                p1 = max(g1[s]["p"], 1e-300)
                p2 = max(g2[s]["p"], 1e-300)
                f.write(f"{s}\t{-math.log10(p1):.6f}\t{-math.log10(p2):.6f}\t{g1[s]['eaf']}\t{g1[s]['var']}\n")
    rcode = '''
suppressPackageStartupMessages(library(coloc))
base <- "%s"
genes <- c(%s)
cat("gene\\tn\\tH4_5\\tH4_6\\tBF4_BF3\\n")
for (g in genes) {
  f <- file.path(base, sprintf("R13_godmc_coloc_%%s.tsv", g))
  d <- read.table(f, header=TRUE)
  if (nrow(d) < 30) { cat(sprintf("%%s\\t%%d\\tNA\\tNA\\tNA\\n", g, nrow(d))); next }
  g1 <- list(pvals=d$log10p_gwas, MAF=d$MAF, N=79869, type="cc", s=12024/79869, snp=as.character(d$snp))
  g2 <- list(pvals=d$log10p_mqtl, MAF=d$MAF, N=27229, type="quant", snp=as.character(d$snp))
  stopifnot(identical(g1$snp, g2$snp))
  a5 <- suppressWarnings(coloc.abf(g1,g2,p1=1e-4,p2=1e-4,p12=1e-5))
  a6 <- suppressWarnings(coloc.abf(g1,g2,p1=1e-4,p2=1e-4,p12=1e-6))
  lse <- function(x) { m <- max(x); m + log(sum(exp(x-m))) }
  l = a5$results
  bf4 <- lse(l$lABF.df1 + l$lABF.df2)
  bf3 <- lse(l$lABF.df1 + log(1-exp(pmin(0,l$lABF.df2))))
  cat(sprintf("%%s\\t%%d\\t%%.6f\\t%%.6f\\t%%.4f\\n", g, nrow(d),
      as.numeric(a5$summary["PP.H4.abf"]), as.numeric(a6$summary["PP.H4.abf"]), as.numeric(exp(bf4-bf3))))
}
''' % (BASE, ",".join(f'"{g}"' for g, *_ in lines))
    open(f"{BASE}/R13_godmc_coloc.R", "w").write(rcode)
    r = subprocess.run(["Rscript", f"{BASE}/R13_godmc_coloc.R"], capture_output=True, text=True)
    print(r.stdout, r.stderr[-500:], flush=True)
    for ln in r.stdout.strip().splitlines()[1:]:
        p = ln.split("\t")
        if len(p) == 5:
            for row in out["leads"]:
                if row["gene"] == p[0]:
                    row["n_coloc"] = int(p[1])
                    row["h4_p12e5"] = None if p[2] == "NA" else float(p[2])
                    row["h4_p12e6"] = None if p[3] == "NA" else float(p[3])
                    row["bf4_bf3"] = None if p[4] == "NA" else float(p[4])
    out["summary"] = {"n_eval": sum(1 for r in out["leads"] if r.get("h4_p12e5") is not None),
                      "n_h4_ge_08": sum(1 for r in out["leads"] if (r.get("h4_p12e5") or 0) >= 0.8),
                      "n_bf4_bf3_gt_1": sum(1 for r in out["leads"] if (r.get("bf4_bf3") or 0) > 1)}
    json.dump(out, open(f"{BASE}/R13_godmc_coloc.json", "w"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
