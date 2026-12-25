"""
为 coloc-SuSiE 构建每个 lead 区域的 LD 矩阵。
GWAS(eQTLGen aligned) 是 GRCh38; 1000G phase3 是 GRCh37。
用 UCSC hg38ToHg19 chain liftOver, 按坐标+无序等位基因对匹配 1000G,
并按 GWAS alt(效应等位基因)定向基因型, 计算 SNPxSNP 相关矩阵。
"""
import pandas as pd, pyliftover, pysam, numpy as np, time, pickle, os

BASE = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"
CHAIN = "/tmp/hg38ToHg19.over.chain.gz"
V1000 = {
    9: "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr9.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
    10: "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr10.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
    11: "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr11.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
    15: "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr15.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
    6: "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr6.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
}
GENES = {
    "GLIS3": 9, "CDKAL1": 6,
}
lo = pyliftover.LiftOver(CHAIN)

def fetch_1000(chrom, center):
    url = V1000[chrom]
    g = {}
    for att in range(5):
        try:
            tb = pysam.TabixFile(url)
            rows = list(tb.fetch(str(chrom), center - 300000, center + 300000))
            tb.close()
            for r in rows:
                x = r.split("\t")
                gt = np.array([int(v.split("|")[0]) + int(v.split("|")[1]) for v in x[9:]], dtype=float)
                g[(int(x[1]), frozenset([x[3], x[4]]))] = (x[3], x[4], gt)
            return g
        except Exception as e:
            if att == 4:
                print("  FETCH FAIL", chrom, repr(e)[:80], flush=True)
                return g
            time.sleep(4)
    return g

def main():
    summary = {}
    for gene, chrom in GENES.items():
        al = pd.read_csv(f"{BASE}/aligned/{gene}.tsv", sep="\t")
        gw = pd.read_csv(f"{BASE}/gwas_regions/{gene}.tsv", sep="\t")
        snps_set = set(al.snp)
        pos38 = {r.rsid: (int(r.chrom), int(r.pos), r.ref, r.alt)
                 for _, r in gw.iterrows() if r.rsid in snps_set}
        center = int(np.median([p[1] for p in pos38.values()]))
        pos37 = {}
        for rs, (c, p, ref, alt) in pos38.items():
            hits = lo.convert_coordinate("chr" + str(c), p)
            if hits:
                pos37[rs] = (int(hits[0][1]), ref, alt)
        g1000 = fetch_1000(chrom, center)
        snps, gts = [], []
        for rs in al.snp:
            if rs not in pos37:
                continue
            p, ref, alt = pos37[rs]
            key = (p, frozenset([ref, alt]))
            if key not in g1000:
                continue
            g_ref, g_alt, gt = g1000[key]
            gtx = gt if g_alt == alt else 2 - gt
            snps.append(rs); gts.append(gtx)
        if len(snps) < 20:
            print(f"{gene}: too few matched ({len(snps)}), skip", flush=True)
            summary[gene] = {"matched": len(snps), "error": "too few"}
            continue
        G = np.array(gts)
        ld = np.nan_to_num(np.corrcoef(G))
        mind = np.linalg.eigvalsh(ld).min()
        # 轻微正则化确保正定
        if mind < 1e-6:
            ld = ld + np.eye(len(snps)) * (1e-4 - mind)
        out = {"snps": snps, "ld": ld, "freq": G.mean(axis=0) / 2, "center": center, "n1000": G.shape[1]}
        pickle.dump(out, open(f"{BASE}/ld_{gene}.pkl", "wb"))
        pd.DataFrame(ld, index=snps, columns=snps).to_csv(f"{BASE}/ld_{gene}.csv")
        sub = al.set_index("snp").loc[snps]
        sub.to_csv(f"{BASE}/aligned4susie_{gene}.tsv", sep="\t")
        off = ld[np.triu_indices(len(snps), 1)]
        summary[gene] = {"matched": len(snps), "n_total": len(al), "n1000": G.shape[1],
                         "mean_r2": round(float(np.mean(off ** 2)), 4), "min_eigen": round(float(mind), 5),
                         "center": center}
        print(f"{gene}: matched {len(snps)}/{len(al)}, n1000={G.shape[1]}, mean_r2={np.mean(off**2):.4f}, mineig={mind:.5f}", flush=True)
        time.sleep(2)
    pickle.dump(summary, open(f"{BASE}/ld_build_summary.pkl", "wb"))
    print("done", flush=True)

if __name__ == "__main__":
    main()
