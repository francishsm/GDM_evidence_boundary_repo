# -*- coding: utf-8 -*-
# R64c: 重采 eQTLGen API（保留 assessed/other allele），构建等位对齐的 SuSiE 输入
import urllib.request, urllib.parse, json, os
base="https://eqtlgen.molgeniscloud.org/api/v2/eqtlgen_v2_cis_eqtl"
attrs="pvalue,zscore,assessed_allele,other_allele,SNP(ID),nr_samples"
genes=json.load(open("gene_ensembl.json"))
keep={"NUDT5","MYO5C","KCNJ11","GLIS3","CDKAL1"}

def fetch_all(eid):
    items=[]; start=0; num=1000
    while True:
        p={"num":num,"start":start,"attrs":attrs,"q":f"gene.ID=like={eid}"}
        url=base+"?"+urllib.parse.urlencode(p)
        d=json.load(urllib.request.urlopen(url,timeout=90))
        total=d.get("total",0); batch=d.get("items",[])
        items.extend(batch); start+=len(batch)
        if start>=total or not batch: break
    return items

comp={"A":"T","T":"A","C":"G","G":"C"}
for g in keep:
    eid=genes[g]
    items=fetch_all(eid)
    best={}
    for it in items:
        snp=(it.get("SNP") or {}).get("ID")
        if not snp or not it.get("assessed_allele"): continue
        pv=it.get("pvalue") or 1
        if snp not in best or pv<best[snp]["pvalue"]:
            best[snp]={"p":pv,"z":it.get("zscore"),"ea":it["assessed_allele"],
                       "oa":it.get("other_allele"),"n":it.get("nr_samples")}
    gwas={}
    for line in open(f"gwas_regions/{g}.tsv").read().splitlines()[1:]:
        x=line.split('\t')
        if len(x)>=10: gwas[x[8]]={"chrom":x[0],"pos":x[1],"EA":x[2],"OA":x[3],
                                   "beta":float(x[4]),"se":float(x[5]),
                                   "eaf":float(x[6]),"p":float(x[7])}
    n_out=0; n_flip=0; n_ambig=0; n_pal=0
    with open(f"aligned2_{g}.tsv","w") as f:
        f.write("snp\tgwas_p\tmaf\tgwas_beta\tgwas_se\teqtl_p\teqtl_z\teqtl_n\tflip\tambiguous_pal\n")
        for snp,b in best.items():
            G=gwas.get(snp)
            if not G or b["z"] is None: continue
            ea,oa,GEA,GOA=b["ea"],b["oa"],G["EA"],G["OA"]
            if ea is None or GEA is None: continue
            flip=0
            if ea==GEA: flip=1                       # 同效应等位
            elif ea==GOA: flip=-1                    # eQTL效应=GDP非效应
            elif comp.get(ea)==GEA: flip=1           # 链互补同效应
            elif comp.get(ea)==GOA: flip=-1
            else: continue                            # 等位完全不一致，剔除
            if flip==-1: n_flip+=1
            maf=G["eaf"] if flip==1 else 1-G["eaf"]  # eQTL侧MAF按其效应等位
            pal = (GEA in "AT" and GOA in "AT") or (GEA in "CG" and GOA in "CG")
            ambig = 0
            if pal:
                n_pal+=1
                if 0.42<=maf<=0.58: ambig=1; n_ambig+=1
            z=float(b["z"])*flip
            f.write(f"{snp}\t{G['p']}\t{maf:.6f}\t{G['beta']}\t{G['se']}\t{b['p']}\t{z}\t{b['n']}\t{flip}\t{ambig}\n")
            n_out+=1
    print(f"{g:8s} api={len(items):4d} 输出={n_out:4d} 翻向={n_flip:3d} 回文={n_pal:3d} 歧义剔除={n_ambig:3d}",flush=True)
print("done")
