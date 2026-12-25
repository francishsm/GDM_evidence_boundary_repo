"""R72c-v2: 用本地 .tbi 索引计算目标区域的 gzip 块偏移,
通过 HTTP Range 只抓取所需区域 (几 MB) 而非整条 438MB VCF, 构建 CHB 亚组 LD。
"""
import gzip, json, os, struct, subprocess, time, urllib.request, zlib
import numpy as np, pandas as pd, pyliftover

ART = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000"
BASE = f"{ART}/orthocoloc"
CHAIN = "/tmp/hg38ToHg19.over.chain.gz"
PANEL = "/tmp/panel_v3.txt"
V1000 = {
    9: "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr9.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
    10: "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr10.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
    11: "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr11.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
    15: "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr15.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
    6: "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr6.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
}
GENES = {"NUDT5": 10, "MYO5C": 15, "KCNJ11": 11, "GLIS3": 9, "CDKAL1": 6}

def read_tbi(tbi_path):
    """返回 (n_ref, linear_offsets_by_ref, chunks_by_ref_bin)"""
    raw = gzip.open(tbi_path, "rb").read()
    assert raw[:4] == b"TBI\x01"
    p = 4
    n_ref = struct.unpack_from("<i", raw, p)[0]; p += 4
    bins, lin = [], []
    for _ in range(n_ref):
        n_bin = struct.unpack_from("<i", raw, p)[0]; p += 4
        bd = {}
        for _ in range(n_bin):
            b, nc = struct.unpack_from("<II", raw, p); p += 8
            ch = []
            for _ in range(nc):
                beg, end = struct.unpack_from("<QQ", raw, p); p += 16
                ch.append((beg, end))
            bd[b] = ch
        bins.append(bd)
        n_intv = struct.unpack_from("<i", raw, p)[0]; p += 4
        lo = list(struct.unpack_from("<%dQ" % n_intv, raw, p)); p += 8 * n_intv
        lin.append(lo)
    return bins, lin

def region_start_offset(tbi, chrom1, beg0):
    """根据线性索引返回该位置所在 16kb 窗口的压缩字节偏移"""
    _, lin = tbi
    idx = chrom1 - 1
    wi = beg0 // 16384
    lo = lin[idx]
    if wi >= len(lo):
        return None
    return lo[wi] >> 16

def fetch_region(url, start_byte, chrom, beg, end, max_bytes=80_000_000):
    """从 gzip 块边界起流式 Range 抓取并解压, 直到 POS > end"""
    req = urllib.request.Request(url, headers={"Range": f"bytes={start_byte}-{start_byte+max_bytes-1}"})
    d = zlib.decompressobj(16 + zlib.MAX_WBITS)
    buf = ""
    rows = []
    t0 = time.time()
    with urllib.request.urlopen(req, timeout=120) as r:
        while True:
            chunk = r.read(65536)
            if not chunk:
                break
            try:
                data = d.decompress(chunk)
            except zlib.error:
                break
            buf += data.decode("utf-8", errors="replace")
            lines = buf.split("\n")
            buf = lines.pop()
            for ln in lines:
                if not ln or ln.startswith("#"):
                    continue
                p = ln.split("\t")
                if int(p[0]) != chrom:
                    continue
                pos = int(p[1])
                if pos >= beg:
                    rows.append(ln)
                if pos > end:
                    return rows, time.time() - t0
    return rows, time.time() - t0

def chb_indices(url):
    req = urllib.request.Request(url, headers={"Range": "bytes=0-65535"})
    hdr = b""
    with urllib.request.urlopen(req, timeout=60) as r:
        hdr = r.read(65536)
    lines = hdr.decode("utf-8", errors="replace").split("\n")
    samples = None
    for ln in lines:
        if ln.startswith("#CHROM"):
            samples = ln.split("\t")[9:]
            break
    if samples is None:
        raise RuntimeError("header not in first 64KB")
    panel = pd.read_csv(PANEL, sep="\t").set_index("sample")
    return [i for i, s in enumerate(samples)
            if panel.loc[s, "super_pop"] == "EAS" and panel.loc[s, "pop"] == "CHB"]

def main():
    if not os.path.exists(PANEL):
        urllib.request.urlretrieve(
            "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel", PANEL)
    lo = pyliftover.LiftOver(CHAIN)
    summary = {}
    for gene, chrom in GENES.items():
        tbi = f"{BASE}/ALL.chr{chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi"
        tbi_obj = read_tbi(tbi)
        al = pd.read_csv(f"{BASE}/aligned4susie_{gene}.tsv", sep="\t")
        gw = pd.read_csv(f"{BASE}/gwas_regions/{gene}.tsv", sep="\t")
        snps_set = set(al.snp)
        pos38 = {r.rsid: (int(r.chrom), int(r.pos), r.ref, r.alt)
                 for _, r in gw.iterrows() if r.rsid in snps_set}
        pos37 = {}
        for rs, (c, p, ref, alt) in pos38.items():
            hits = lo.convert_coordinate("chr" + str(c), p)
            if hits:
                pos37[rs] = (int(hits[0][1]), ref, alt)
        p37 = [v[0] for v in pos37.values()]
        beg, end = min(p37) - 20000, max(p37) + 20000
        start_byte = region_start_offset(tbi_obj, chrom, beg)
        print(f"[{gene}] chr{chrom} {beg}-{end} start_byte={start_byte}", flush=True)
        url = V1000[chrom]
        chb_idx = chb_indices(url)
        rows, dt = fetch_region(url, start_byte, chrom, beg, end)
        g1000 = {}
        for ln in rows:
            x = ln.split("\t")
            gt = np.array([int(x[9+i].split("|")[0]) + int(x[9+i].split("|")[1])
                           for i in chb_idx], dtype=float)
            g1000[(int(x[1]), frozenset([x[3], x[4]]))] = (x[3], x[4], gt)
        snps, gts = [], []
        for rs in al.snp:
            if rs not in pos37: continue
            p, ref, alt = pos37[rs]
            k = (p, frozenset([ref, alt]))
            if k not in g1000: continue
            g_ref, g_alt, gt = g1000[k]
            snps.append(rs); gts.append(gt if g_alt == alt else 2 - gt)
        maf = np.array([g.mean()/2 for g in gts]) if gts else np.array([])
        keep = [i for i, m in enumerate(maf) if m >= 0.005]
        snps = [snps[i] for i in keep]; gts = [gts[i] for i in keep]
        G = np.array(gts)
        if G.shape[0] < 20:
            summary[gene] = {"matched": G.shape[0], "error": "too few"}
            print(f"[{gene}] too few matched {G.shape[0]}", flush=True); continue
        ld = np.nan_to_num(np.corrcoef(G))
        mind = np.linalg.eigvalsh(ld).min()
        if mind < 1e-6: ld += np.eye(len(snps)) * (1e-4 - mind)
        pd.DataFrame(ld, index=snps, columns=snps).to_csv(f"{BASE}/ld_chb_{gene}.csv")
        off = ld[np.triu_indices(len(snps), 1)]
        summary[gene] = {"matched": len(snps), "n_chb": G.shape[1],
                         "mean_r2": round(float(np.mean(off**2)), 4),
                         "min_eigen": round(float(mind), 5), "fetch_sec": round(dt, 1)}
        print(f"[{gene}] matched {len(snps)}, n_chb={G.shape[1]}, mean_r2={np.mean(off**2):.4f}, "
              f"fetch={dt:.1f}s", flush=True)
    json.dump(summary, open(f"{BASE}/ld_chb_summary.json", "w"), indent=1)
    print("DONE", flush=True)

if __name__ == "__main__":
    main()
