# -*- coding: utf-8 -*-
"""R13: GoDMC independent whole-blood cis-mQTL API at the 11 GDM leads.
Whole-blood methylation is a negative/positive control molecular layer relative to placenta.
"""
import json, time, urllib.request

BASE = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r13"
REPO = "/workspace/GDM_evidence_boundary_repo"
LEADS = json.load(open(f"{REPO}/results/R12_gendip_replication.json"))["leads"]


def get(url, retries=5):
    for k in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            if k == retries - 1:
                return {"error": str(e)}
            time.sleep(1.5 * (k + 1))


def main():
    out = {"question": "Do the 11 GDM leads have independent cis-mQTL support in GoDMC (whole blood, n=27,229, 35 cohorts)?",
           "source": "http://api.godmc.org.uk/v0.1/assoc_meta/rsid/<rsid> (GoDMC meta-analysis, Meffil/Matrix eQTL/random METAL)",
           "tissue": "whole blood (NOT placenta)", "leads": []}
    for l in LEADS:
        rs = l["rsid"]
        d = get(f"http://api.godmc.org.uk/v0.1/assoc_meta/rsid/{rs}")
        assocs = d.get("assoc_meta", [])
        cis = [a for a in assocs if a.get("cistrans") is True]
        gws_cis = [a for a in cis if a.get("pval", 1) < 5e-8]
        best = sorted(cis, key=lambda a: a.get("pval", 1))[:3]
        cpg_info = []
        for a in best:
            ci = get(f"http://api.godmc.org.uk/v0.1/info/cpg/{a['cpg']}")
            cpg_info.append({"cpg": a["cpg"], "p": a.get("pval"), "beta_a1": a.get("beta_a1"),
                             "a1": a.get("a1"), "a2": a.get("a2"), "samplesize": a.get("samplesize"),
                             "info": ci[:3] if isinstance(ci, list) else ci.get("cpg", ci)})
        row = {"gene": l["gene"], "rsid": rs, "chr": l["chr"], "pos": l["pos"],
               "n_assoc": len(assocs), "n_cis": len(cis), "n_cis_gws": len(gws_cis),
               "best_cis": cpg_info, "error": d.get("error")}
        out["leads"].append(row)
        print(l["gene"], rs, "cis", len(cis), "gws", len(gws_cis),
              "bestP", best[0].get("pval") if best else None, flush=True)
    n_any = sum(1 for r in out["leads"] if r["n_cis_gws"] > 0)
    out["summary"] = {"n_leads": len(LEADS), "n_with_cis_gws": n_any,
                      "total_cis_assocs": sum(r["n_cis"] for r in out["leads"]),
                      "interpretation": "Whole-blood cis-mQTL is an independent molecular layer; lack of support does not test placental methylation."}
    json.dump(out, open(f"{BASE}/R13_godmc_mqtl.json", "w"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
