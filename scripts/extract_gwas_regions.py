import pysam, time, os
url="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90566001-GCST90567000/GCST90566419/harmonised/GCST90566419.h.tsv.gz"
leads={'GLIS3':(9,4292083),'PAX4':(7,127613496),'SLC30A8':(8,117179236),
'KCNJ11':(11,17393643),'MTNR1B':(11,92964815),'DGKB':(7,15023805),
'CDKAL1':(6,20680447),'PCSK1':(5,96391471),'FOXA2':(20,22576461),
'NUDT5':(10,12260608),'MYO5C':(15,52295543)}
hdr="chrom\tpos\tref\talt\tbeta\tse\teaf\tpvalue\trsid\tn"
os.makedirs("gwas_regions",exist_ok=True)
for gene,(c,p) in leads.items():
    out=f"gwas_regions/{gene}.tsv"
    if os.path.exists(out) and os.path.getsize(out)>1000:
        print(f"{gene}: 已存在,跳过",flush=True); continue
    for attempt in range(5):
        try:
            tb=pysam.TabixFile(url)
            rows=list(tb.fetch(c,p-100000,p+100000))
            tb.close()
            with open(out,"w") as f:
                f.write(hdr+"\n")
                for r in rows:
                    x=r.split('\t')
                    f.write("\t".join([x[0],x[1],x[2],x[3],x[4],x[5],x[6],x[7],x[8],x[10]])+"\n")
            print(f"{gene:8s} {c}:{p} -> {len(rows)} SNPs OK",flush=True)
            break
        except Exception as e:
            print(f"{gene} 尝试{attempt+1}失败: {str(e)[:60]}",flush=True)
            time.sleep(4)
    else:
        print(f"{gene} 全部重试失败",flush=True)
print("GWAS区域导出完成",flush=True)
