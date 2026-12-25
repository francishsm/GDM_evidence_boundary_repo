#!/usr/bin/env python3
"""R72: 从 Liu 2026 中国孕期 GWAS (SSF) 与 EGG 母系效应文件中提取 11 个 lead SNP,
按发现阶段 ALT(效应等位基因) 做等位对齐, 输出汇总表。"""
import gzip, csv, json, os, sys

ART = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000"
REG = f"{ART}/orthocoloc/gwas_regions"
LIU = f"{ART}/liu2026_chinese_gestation"
EGG = f"{ART}/egg_maternal_effect_NG2019.txt.gz"
OUT = f"{ART}/orthocoloc/r72_lead_lookup.csv"

LEADS = [("GLIS3","rs10758593"),("PAX4","rs2233580"),("SLC30A8","rs35859536"),
         ("KCNJ11","rs4148646"),("MTNR1B","rs10466351"),("DGKB","rs10487796"),
         ("CDKAL1","rs9348441"),("PCSK1","rs2882298"),("FOXA2","rs6113722"),
         ("NUDT5","rs10795945"),("MYO5C","rs149336329")]

# 发现阶段 lead 信息：以 R12_gendip_replication.json 的 discovery EA 为统一效应等位基准
# (gwas_regions/*.tsv 的 beta 恒为 ref 等位方向，非 EA 方向；R16/R16b 均用 R12 EA)
r12 = json.load(open("/workspace/GDM_evidence_boundary_repo/results/R12_gendip_replication.json"))
r12_by_rs = {l["rsid"]: l["discovery"] for l in r12["leads"]}
meta = {}
for gene, rsid in LEADS:
    with open(f"{REG}/{gene}.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["rsid"] == rsid:
                d = r12_by_rs[rsid]
                ea, oa = d["ea"].upper(), d["oa"].upper()
                # R12 EA 方向的 beta: 若 EA==ref 取 gwas_regions beta，否则取反
                disc_beta_ea = float(row["beta"]) if ea == row["ref"].upper() else -float(row["beta"])
                disc_eaf_ea = float(row["eaf"]) if ea == row["ref"].upper() else 1 - float(row["eaf"])
                meta[rsid] = dict(gene=gene, chrom=row["chrom"], pos=row["pos"],
                                  ref=row["ref"].upper(), alt=row["alt"].upper(),
                                  ea=ea, oa=oa,
                                  disc_beta=disc_beta_ea, disc_se=float(row["se"]),
                                  disc_eaf=disc_eaf_ea, disc_p=float(row["pvalue"]))
                break
assert len(meta) == 11

SOURCES = {
    "liu2026_GDM": (f"{LIU}/GCST90837243.tsv.gz", "SSF"),
    "liu2026_BW":  (f"{LIU}/GCST90837223.tsv.gz", "SSF"),
    "liu2026_BMI_in_pregnancy": (f"{LIU}/GCST90837224.tsv.gz", "SSF"),
    "liu2026_FPG": (f"{LIU}/GCST90837241.tsv.gz", "SSF"),
    "liu2026_HbA1c": (f"{LIU}/GCST90837246.tsv.gz", "SSF"),
    "egg_maternal_BW": (EGG, "EGG"),
}

def orient(ea, oa, beta, eaf, m):
    """Align source effect allele to R12 discovery EA (全稿统一基准)."""
    ea, oa = ea.upper(), oa.upper()
    if ea == m["ea"] and oa == m["oa"]:
        return float(beta), float(eaf), "OK"
    if ea == m["oa"] and oa == m["ea"]:
        return -float(beta), 1 - float(eaf), "FLIP"
    return float(beta), float(eaf), "ALLELE_MISMATCH"

rows = []
for src, (path, fmt) in SOURCES.items():
    if not os.path.exists(path):
        print(f"[SKIP] missing {src}: {path}", flush=True); continue
    found = {}
    n = 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        hdr = [h.strip() for h in hdr]
        idx = {h: i for i, h in enumerate(hdr)}
        rs_col = idx.get("SNP") if fmt == "SSF" else idx.get("RSID")
        ea_col = idx.get("effect_allele") if fmt == "SSF" else idx.get("ea")
        oa_col = idx.get("other_allele") if fmt == "SSF" else idx.get("nea")
        be_col = idx.get("beta"); se_col = idx.get("standard_error") if fmt == "SSF" else idx.get("se")
        af_col = idx.get("effect_allele_frequency") if fmt == "SSF" else idx.get("eaf")
        p_col  = idx.get("p_value") if fmt == "SSF" else idx.get("p")
        print(f"[{src}] header ok, rs={rs_col} ea={ea_col} n_cols={len(hdr)}", flush=True)
        try:
            for ln in f:
                n += 1
                p = ln.rstrip("\n").split("\t")
                if len(p) <= max(rs_col, ea_col, oa_col, be_col, se_col):
                    continue
                rs = p[rs_col].strip()
                if rs not in meta:
                    continue
                ea, oa = p[ea_col].strip(), p[oa_col].strip()
                try:
                    b = float(p[be_col]); se = float(p[se_col])
                    af = float(p[af_col]) if af_col is not None and p[af_col].strip() not in ("", "NA") else ""
                    pv = float(p[p_col]) if p_col is not None and p[p_col].strip() not in ("", "NA") else ""
                except ValueError:
                    continue
                ba, afa, status = orient(ea, oa, b, af, meta[rs])
                found[rs] = dict(source=src, gene=meta[rs]["gene"], rsid=rs,
                                 ea=ea, oa=oa, beta_raw=b, beta_aligned=ba, se=se,
                                 eaf_aligned=afa, p=pv, orient=status,
                                 n_total=n)
        except EOFError:
            print(f"[{src}] INCOMPLETE gzip (truncated at {n} rows) — SKIP", flush=True)
            found = {}
    for gene, rsid in LEADS:
        if rsid in found:
            rows.append(found[rsid])
        else:
            rows.append(dict(source=src, gene=gene, rsid=rsid, ea="", oa="",
                             beta_raw="", beta_aligned="", se="", eaf_aligned="", p="",
                             orient="NOT_FOUND", n_total=n))
    print(f"[{src}] scanned {n} rows, found {len(found)}/11", flush=True)

cols = ["source","gene","rsid","ea","oa","beta_raw","beta_aligned","se","eaf_aligned","p","orient","n_total"]
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader(); w.writerows(rows)
json.dump(meta, open(f"{ART}/orthocoloc/r72_lead_meta.json","w"), indent=1)
print("WROTE", OUT, flush=True)
