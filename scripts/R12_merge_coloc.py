# -*- coding: utf-8 -*-
"""合并 R12 lead 结果与 R coloc 结果，并做独立性诊断统计。"""
import json, math, os, subprocess, statistics

BASE = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion"
d = json.load(open(f"{BASE}/R12_gendip_lead.json"))
R = subprocess.check_output(["Rscript", f"{BASE}/R12_coloc.R"], stderr=subprocess.DEVNULL).decode()
tab = {}
for ln in R.strip().split("\n"):
    if ln.startswith("gene\t"): continue
    p = ln.split("\t")
    if len(p) < 7: continue
    def fnum(x):
        try: return float(x)
        except: return None
    tab[(p[0], p[1])] = {"n": int(p[2]), "H4_p12e5": fnum(p[3]), "H4_p12e6": fnum(p[4]),
                         "H3_p12e5": fnum(p[5]), "max_SNP_PP_H4": fnum(p[6])}
for row in d["leads"]:
    row["coloc"] = {t: tab.get((row["gene"], t)) for t in ["GenDiP_EAS", "GenDiP_EUR"]}

def ks_test(x, mean0, sd0):
    """与半正态(mean=mean0,sd=sd0)的KS检验D与近似P"""
    from math import erf, sqrt
    xs = sorted(x); n = len(xs)
    cdf = lambda v: erf(v / (sd0 * sqrt(2)))
    D = max(max(abs((i+1)/n - cdf(v)), abs(i/n - cdf(v))) for i, v in enumerate(xs))
    # Kolmogorov asymptotic P
    lam = (sqrt(n) + 0.12 + 0.11/sqrt(n)) * D
    p = 2 * sum((-1)**(k-1) * math.exp(-2*k*k*lam*lam) for k in range(1, 101))
    return D, max(0.0, min(1.0, p))

for src in ["Liu2026", "GenDiP_EAS", "GenDiP_EUR"]:
    ok = [r["leads"].get(src, {}) for r in d["leads"] if r["leads"].get(src, {}).get("status") == "OK"]
    zs = [x["z_diff_vs_Gu"] for x in ok if x.get("z_diff_vs_Gu") is not None]
    D, p = ks_test(zs, 0.798, 0.523) if len(zs) >= 5 else (None, None)
    d.setdefault("summary", {})[src] = {
        "n_OK": len(ok),
        "n_same_direction": sum(1 for x in ok if x.get("same_direction")),
        "n_nominal_p05": sum(1 for x in ok if x.get("nominal_p_lt_05")),
        "n_GWS": sum(1 for x in ok if x.get("gws_p_lt_5e8")),
        "mean_z_diff_vs_Gu": statistics.mean(zs) if zs else None,
        "median_z_diff_vs_Gu": statistics.median(zs) if zs else None,
        "n_z_lt_05": sum(1 for z in zs if z < 0.5),
        "KS_D_vs_halfnormal": D, "KS_p": p,
        "n_H4_ge08_p12e5": sum(1 for r in d["leads"] if (r.get("coloc", {}).get(src) or {}).get("H4_p12e5", 0) >= 0.8),
        "n_H4_ge08_p12e6": sum(1 for r in d["leads"] if (r.get("coloc", {}).get(src) or {}).get("H4_p12e6", 0) >= 0.8),
    }
json.dump(d, open(f"{BASE}/R12_gendip_replication.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(d["summary"], ensure_ascii=False, indent=1))
