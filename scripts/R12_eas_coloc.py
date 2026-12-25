# -*- coding: utf-8 -*-
"""提取 Gu2025 × GenDiP EAS GDM 11 个 lead ±250kb 区域 TSV 供 R coloc.abf。"""
import gzip, json, os

BASE = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion"
leads = [r for r in json.load(open(f"{BASE}/fix5_independent_china_results.json"))["rows"] if r["status"] == "OK"]
WIN = 250000
by_chrom = {}
for l in leads:
    by_chrom.setdefault(str(l["chr"]).replace("chr", ""), []).append(l)

def extract(path, rscol="rs_id"):
    reg = {l["gene"]: {} for l in leads}
    with gzip.open(path, "rt") as f:
        h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
        for line in f:
            p = line.rstrip("\n").split("\t")
            ch = str(p[ix["chromosome"]]).replace("chr", "")
            if ch not in by_chrom: continue
            try: pos = int(p[ix["base_pair_location"]])
            except ValueError: continue
            for l in by_chrom[ch]:
                if abs(pos - int(l["pos"])) <= WIN:
                    try:
                        reg[l["gene"]][p[ix[rscol]]] = {
                            "ea": p[ix["effect_allele"]].upper(), "oa": p[ix["other_allele"]].upper(),
                            "beta": float(p[ix["beta"]]), "se": float(p[ix["standard_error"]]),
                            "eaf": float(p[ix["effect_allele_frequency"]]), "p": float(p[ix["p_value"]]),
                        }
                    except ValueError: continue
    return reg

A = extract(f"{BASE}/GCST90566419_full.tsv.gz")
B = extract(f"{BASE}/GCST90841456_EAS_GDM.tsv.gz")
for l in leads:
    g = l["gene"]
    a, b = A[g], B[g]
    common = sorted(set(a) & set(b))
    with open(f"{BASE}/R12_coloc_{g}_GenDiP_EAS.tsv", "w") as fo:
        fo.write("beta1\tvar1\tbeta2\tvar2\teaf\n")
        for rs in common:
            x, y = a[rs], b[rs]
            s = 1 if (y["ea"] == x["ea"] and y["oa"] == x["oa"]) else -1 if (y["ea"] == x["oa"] and y["oa"] == x["ea"]) else None
            if s is None: continue
            fo.write(f"{x['beta']}\t{x['se']**2}\t{s*y['beta']}\t{y['se']**2}\t{min(x['eaf'],1-x['eaf'])}\n")
    print(g, "common", len(common))
