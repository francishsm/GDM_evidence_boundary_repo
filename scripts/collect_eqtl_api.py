import urllib.request, urllib.parse, json, time, os
base="https://eqtlgen.molgeniscloud.org/api/v2/eqtlgen_v2_cis_eqtl"
attrs="pvalue,gene(*),SNP(*),zscore,FDR,nr_samples,nr_cohorts,assessed_allele,other_allele"
genes=json.load(open("gene_ensembl.json"))
os.makedirs("aligned",exist_ok=True)

def fetch_all(eid):
    items=[]; start=0; num=1000
    while True:
        p={"num":num,"start":start,"attrs":attrs,"q":f"gene.ID=like={eid}"}
        url=base+"?"+urllib.parse.urlencode(p)
        for attempt in range(4):
            try:
                d=json.load(urllib.request.urlopen(url,timeout=60)); break
            except Exception as e:
                if attempt==3: raise
                time.sleep(2)
        total=d.get("total",0); batch=d.get("items",[])
        items.extend(batch); start+=len(batch)
        if start>=total or not batch: break
    return items,total

summary={}
for gene,eid in genes.items():
    items,total=fetch_all(eid)
    # 按 SNP.ID 去重(取最小pvalue)
    best={}
    for it in items:
        snp=(it.get("SNP") or {}).get("ID")
        if not snp: continue
        pv=it.get("pvalue") or 1
        if snp not in best or pv<best[snp]["pvalue"]:
            best[snp]={"snp":snp,"pvalue":pv,"zscore":it.get("zscore"),
                       "nr_samples":it.get("nr_samples"),"FDR":it.get("FDR"),
                       "allele":it.get("assessed_allele"),"other":it.get("other_allele"),
                       "gene_id":(it.get("gene") or {}).get("ID")}
    # 读取GWAS区域
    gf=f"gwas_regions/{gene}.tsv"
    gwas={}
    if os.path.exists(gf):
        for line in open(gf).read().splitlines()[1:]:
            x=line.split('\t')
            if len(x)>=10:
                gwas[x[8]]={"pvalue":float(x[7]),"eaf":float(x[6]),"beta":float(x[4]),"se":float(x[5])}
    common=set(best)&set(gwas)
    # 导出对齐表
    with open(f"aligned/{gene}.tsv","w") as f:
        f.write("snp\tgwas_p\tgwas_eaf\tgwas_beta\tgwas_se\teqtl_p\teqtl_z\teqtl_n\n")
        for snp in common:
            b=best[snp]; g=gwas[snp]
            f.write(f"{snp}\t{g['pvalue']}\t{g['eaf']}\t{g['beta']}\t{g['se']}\t{b['pvalue']}\t{b['zscore']}\t{b['nr_samples']}\n")
    summary[gene]={"ensembl":eid,"api_total":total,"unique_snp":len(best),"gwas_region_snp":len(gwas),"aligned":len(common)}
    print(f"{gene:8s} eQTL={total:4d} 去重={len(best):4d} GWAS区={len(gwas):4d} 对齐={len(common):4d}",flush=True)

json.dump(summary,open("collect_summary.json","w"),indent=1)
print("采集完成")
