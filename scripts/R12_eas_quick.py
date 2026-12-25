# -*- coding: utf-8 -*-
"""GenDiP EAS GDM (GCST90841456) vs Gu2025(发现) 11 lead 级独立性与方向诊断。"""
import gzip, json, math, statistics

BASE = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion"
leads = [r for r in json.load(open(f"{BASE}/fix5_independent_china_results.json"))["rows"] if r["status"] == "OK"]
rs = {r["rsid"]: r for r in leads}

def grab(path, rscol="rs_id"):
    out = {}
    with gzip.open(path, "rt") as f:
        h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
        for line in f:
            p = line.rstrip("\n").split("\t")
            k = p[ix[rscol]]
            if k in rs:
                out[k] = {"ea": p[ix["effect_allele"]].upper(), "oa": p[ix["other_allele"]].upper(),
                          "beta": float(p[ix["beta"]]), "se": float(p[ix["standard_error"]]),
                          "eaf": float(p[ix["effect_allele_frequency"]]),
                          "p": float(p[ix["p_value"]]), "pos": int(p[ix["base_pair_location"]])}
    return out

gu = grab(f"{BASE}/GCST90566419_full.tsv.gz")
eas = grab(f"{BASE}/GCST90841456_EAS_GDM.tsv.gz")
rows = []
for l in leads:
    g = gu.get(l["rsid"]); e = eas.get(l["rsid"])
    if g is None:
        rows.append({"gene": l["gene"], "rsid": l["rsid"], "status": "Gu_absent"}); continue
    s = None
    if e is not None:
        if e["ea"] == g["ea"] and e["oa"] == g["oa"]: s = 1
        elif e["ea"] == g["oa"] and e["oa"] == g["ea"]: s = -1
    ba = None if e is None or s is None else s * e["beta"]
    z = None if ba is None else abs(g["beta"] - ba) / math.sqrt(g["se"]**2 + e["se"]**2)
    rows.append({
        "gene": l["gene"], "rsid": l["rsid"], "chr": l["chr"], "pos": l["pos"],
        "Gu": g, "GenDiP_EAS": e, "sign": s, "beta_EAS_aligned": ba,
        "same_direction": (ba is not None and ba * g["beta"] > 0),
        "nominal": (e is not None and e["p"] < 0.05),
        "GWS": (e is not None and e["p"] < 5e-8),
        "z_diff_vs_Gu": z,
        "status": "OK" if ba is not None else ("absent" if e is None else "allele_mismatch"),
    })

zs = [r["z_diff_vs_Gu"] for r in rows if r["z_diff_vs_Gu"] is not None]
from math import erf, sqrt
def ks_halfnorm(x, sd):
    xs = sorted(x); n = len(xs)
    D = max(max(abs((i+1)/n - erf(v/(sd*sqrt(2)))), abs(i/n - erf(v/(sd*sqrt(2))))) for i, v in enumerate(xs))
    lam = (sqrt(n)+0.12+0.11/sqrt(n))*D
    p = 2*sum((-1)**(k-1)*math.exp(-2*k*k*lam*lam) for k in range(1,101))
    return D, max(0.0, min(1.0, p))
D, p = ks_halfnorm(zs, 0.523) if len(zs) >= 5 else (None, None)
out = {"rows": rows,
       "summary": {"n_OK": len(zs), "n_same_direction": sum(1 for r in rows if r["same_direction"]),
                   "n_nominal": sum(1 for r in rows if r["nominal"]),
                   "n_GWS": sum(1 for r in rows if r["GWS"]),
                   "mean_z_diff": statistics.mean(zs) if zs else None,
                   "median_z_diff": statistics.median(zs) if zs else None,
                   "n_z_lt_05": sum(1 for z in zs if z < 0.5),
                   "KS_D": D, "KS_p": p,
                   "interpretation": "若独立，z_diff应服从半正态(mean≈0.798,sd≈0.523)；若mean显著<0.5且KS P<0.01则提示样本重叠。"}}
json.dump(out, open(f"{BASE}/R12_gendip_eas_quick.json", "w"), ensure_ascii=False, indent=1)
for r in rows:
    if r["status"] == "OK":
        print(f"{r['gene']:9s} Gu={r['Gu']['beta']:+.4f}(se{r['Gu']['se']:.4f}) EAS={r['beta_EAS_aligned']:+.4f}(se{r['GenDiP_EAS']['se']:.4f}) P={r['GenDiP_EAS']['p']:.2e} z_diff={r['z_diff_vs_Gu']:.3f}")
    else:
        print(r["gene"], r["status"])
print("SUMMARY", json.dumps(out["summary"], ensure_ascii=False))
