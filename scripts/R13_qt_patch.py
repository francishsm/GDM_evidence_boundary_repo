# -*- coding: utf-8 -*-
"""Retry the two failed pregnancy-qt traits and merge into R13_pregnancy_qt.json."""
import json, math
import R13_qt_fast as F

D = F.D
out = json.load(open(f"{D}/R13_pregnancy_qt.json"))
regions = [(str(l["chr"]), int(l["pos"])) for l in F.LEADS]
patch = {"FPG_EAS": ("GCST90841458", "Fasting glucose during pregnancy, East Asian (n=30,188)"),
         "HbA1c_EUR": ("GCST90841465", "HbA1c during pregnancy, European (n=5,377)")}
cache = {}
for name, (acc, desc) in patch.items():
    if out["traits"].get(name, {}).get("n_lead_hits", 0) > 0:
        continue
    for attempt in range(3):
        try:
            hits, dl, total = F.fetch_lead_rows(acc, regions)
            cache[name] = hits
            out["traits"][name] = dict(acc=acc, desc=desc, bytes_downloaded=dl, total_bytes=total,
                                       n_lead_hits=len([1 for r in hits.values() for p in r if p[8] in F.REGION_RS]))
            print("OK", name, "dl", dl, "hits", out["traits"][name]["n_lead_hits"], flush=True)
            break
        except Exception as e:
            print("retry", name, attempt, str(e)[:80], flush=True)
    else:
        print("STILL FAIL", name, flush=True)
for name, hits in cache.items():
    for r in out["leads"]:
        rs = r["rsid"]
        d = r["discovery"]
        cand = [p for p in hits.get(rs, []) if p[8] == rs]
        if not cand:
            r["traits"][name] = {"status": "lead_not_found"}
            continue
        p = cand[0]
        rec = dict(pos=int(p[1]), ea=p[2].upper(), oa=p[3].upper(), beta=float(p[4]),
                   se=float(p[5]), eaf=float(p[6]), p=float(p[7]), rs=p[8])
        sign = F.align(rec, d["ea"], d["oa"])
        if sign is None:
            r["traits"][name] = {"status": "allele_mismatch", "rec": rec}
            continue
        z_diff = abs(d["beta"] - sign * rec["beta"]) / math.sqrt(d["se"]**2 + rec["se"]**2)
        r["traits"][name] = {"status": "OK", "sign": sign, "beta_aligned": sign * rec["beta"],
            "se": rec["se"], "eaf": rec["eaf"], "p": rec["p"],
            "same_direction": (sign * rec["beta"] > 0) == (d["beta"] > 0),
            "nominal_p_lt_05": rec["p"] < 0.05, "gws_p_lt_5e8": rec["p"] < 5e-8,
            "z_diff_vs_Gu": z_diff}
json.dump(out, open(f"{D}/R13_pregnancy_qt.json", "w"), indent=1, ensure_ascii=False)
for name in ["FPG_EAS", "FPG_EUR", "OGTT1h_EAS", "OGTT1h_EUR", "OGTT2h_EAS", "OGTT2h_EUR", "HbA1c_EAS", "HbA1c_EUR"]:
    ok = [r["traits"][name] for r in out["leads"] if r["traits"].get(name, {}).get("status") == "OK"]
    if ok:
        print(name, "eval", len(ok), "dir", sum(x["same_direction"] for x in ok),
              "nom", sum(x["nominal_p_lt_05"] for x in ok), "gws", sum(x["gws_p_lt_5e8"] for x in ok), flush=True)
