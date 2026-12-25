# -*- coding: utf-8 -*-
"""R12: GenDiP 2026 独立复制与独立性审计。
从 Gu2025(发现)、Liu2026(中国NIPT)、GenDiP EAS GDM(GCST90841456)、
GenDiP EUR GDM(GCST90841457) 四个全量 sumstats 流式提取 11 个 lead ±250kb 区域，
做 (1) lead 方向/显著性；(2) beta 差 z 独立性诊断；(3) 区域 R coloc.abf。
"""
import gzip, json, math, os, subprocess, sys

BASE = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion"
LEADS = [r for r in json.load(open(f"{BASE}/fix5_independent_china_results.json"))["rows"] if r["status"] == "OK"]
WIN = 250000

FILES = {
    "Gu2025": (f"{BASE}/GCST90566419_full.tsv.gz", "rs_id"),
    "Liu2026": (f"{BASE}/GCST90837243_full.tsv.gz", "SNP"),
    "GenDiP_EAS": (f"{BASE}/GCST90841456_EAS_GDM.tsv.gz", "rs_id"),
    "GenDiP_EUR": (f"{BASE}/GCST90841457_EUR_GDM.tsv.gz", "rs_id"),
}

def region_key(chrom):
    return str(chrom).replace("chr", "")

def extract():
    """对每个 lead/chrom 提取区域 SNP 字典 + lead 本身。"""
    reg = {l["gene"]: {} for l in LEADS}
    lead_info = {l["gene"]: {} for l in LEADS}
    by_chrom = {}
    for l in LEADS:
        by_chrom.setdefault(region_key(l["chr"]), []).append(l)
    for src, (path, rs_col) in FILES.items():
        if not os.path.exists(path):
            print("MISSING", path, flush=True); sys.exit(1)
        with gzip.open(path, "rt") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(hdr)}
            need = ["chromosome", "base_pair_location", "effect_allele", "other_allele",
                    "beta", "standard_error", "effect_allele_frequency", "p_value", rs_col]
            for c in need:
                if c not in ix:
                    print("BAD HEADER", src, c, hdr, flush=True); sys.exit(1)
            for line in f:
                p = line.rstrip("\n").split("\t")
                ch = region_key(p[ix["chromosome"]])
                if ch not in by_chrom:
                    continue
                try:
                    pos = int(p[ix["base_pair_location"]])
                except ValueError:
                    continue
                for l in by_chrom[ch]:
                    if abs(pos - int(l["pos"])) <= WIN:
                        rs = p[ix[rs_col]]
                        try:
                            rec = {
                                "rs": rs, "pos": pos,
                                "ea": p[ix["effect_allele"]].upper(),
                                "oa": p[ix["other_allele"]].upper(),
                                "beta": float(p[ix["beta"]]),
                                "se": float(p[ix["standard_error"]]),
                                "eaf": float(p[ix["effect_allele_frequency"]]),
                                "p": float(p[ix["p_value"]]),
                            }
                        except ValueError:
                            continue
                        reg[l["gene"]][src] = reg[l["gene"]].get(src, []) + [rec]
                        if rs == l["rsid"]:
                            lead_info[l["gene"]][src] = rec
        print("extracted", src, flush=True)
    return reg, lead_info

def align(rec, ref_ea, ref_oa):
    if rec["ea"] == ref_ea and rec["oa"] == ref_oa:
        return 1
    if rec["ea"] == ref_oa and rec["oa"] == ref_ea:
        return -1
    return None

def main():
    reg, lead_info = extract()
    out = []
    for l in LEADS:
        g = l["gene"]
        li = lead_info.get(g, {})
        gu = li.get("Gu2025")
        if gu is None:
            out.append({"gene": g, "error": "Gu lead not found"}); continue
        row = {"gene": g, "rsid": l["rsid"], "chr": l["chr"], "pos": l["pos"],
               "discovery": gu, "leads": {}}
        for src in ["Liu2026", "GenDiP_EAS", "GenDiP_EUR"]:
            r = li.get(src)
            if r is None:
                row["leads"][src] = {"status": "lead_absent"}
                continue
            sgn = align(r, gu["ea"], gu["oa"])
            ba = None if sgn is None else sgn * r["beta"]
            z_diff = None
            if sgn is not None and src in ("Liu2026", "GenDiP_EAS"):
                z_diff = abs(gu["beta"] - ba) / math.sqrt(gu["se"]**2 + r["se"]**2)
            row["leads"][src] = {
                "status": "OK" if sgn is not None else "allele_mismatch",
                "sign": sgn, "beta_aligned": ba, "p": r["p"], "se": r["se"],
                "eaf": r["eaf"],
                "same_direction": (ba is not None and (ba * gu["beta"] > 0)),
                "nominal_p_lt_05": (r["p"] < 0.05),
                "gws_p_lt_5e8": (r["p"] < 5e-8),
                "z_diff_vs_Gu": z_diff,
            }
        # 区域 TSV 导出供 R coloc（Gu × EAS, Gu × EUR）
        for tgt in ["GenDiP_EAS", "GenDiP_EUR"]:
            A = {x["rs"]: x for x in reg[g].get("Gu2025", [])}
            B = {x["rs"]: x for x in reg[g].get(tgt, [])}
            common = sorted(set(A) & set(B))
            with open(f"{BASE}/R12_coloc_{g}_{tgt}.tsv", "w") as fo:
                fo.write("beta1\tvar1\tbeta2\tvar2\teaf\n")
                for rs in common:
                    a, b = A[rs], B[rs]
                    s = align(b, a["ea"], a["oa"])
                    if s is None:
                        continue
                    fo.write(f"{a['beta']}\t{a['se']**2}\t{s*b['beta']}\t{b['se']**2}\t{min(a['eaf'],1-a['eaf'])}\n")
        out.append(row)
    json.dump({"leads": out, "window_bp": WIN,
               "sources": list(FILES.keys()),
               "note": "GenDiP_EAS=GCST90841456 (4346 cases/23286 controls); GenDiP_EUR=GCST90841457 (29640 cases/736610 controls)"},
              open(f"{BASE}/R12_gendip_lead.json", "w"), ensure_ascii=False, indent=1)
    # 汇总
    for src in ["Liu2026", "GenDiP_EAS", "GenDiP_EUR"]:
        ok = [r["leads"].get(src, {}) for r in out if r["leads"].get(src, {}).get("status") == "OK"]
        ndir = sum(1 for x in ok if x["same_direction"])
        nnom = sum(1 for x in ok if x["nominal_p_lt_05"])
        ngws = sum(1 for x in ok if x["gws_p_lt_5e8"])
        zs = [x["z_diff_vs_Gu"] for x in ok if x["z_diff_vs_Gu"] is not None]
        print(f"{src}: OK={len(ok)} dir={ndir} nominal={nnom} GWS={ngws} mean_z_diff={sum(zs)/len(zs) if zs else None}", flush=True)

if __name__ == "__main__":
    main()
