# -*- coding: utf-8 -*-
"""R13 external test set: 7 novel independent GDM leads from GenDiP Nat Commun 2026 Table 1
(not among the 11 Chinese discovery leads). Test portability in Gu2025 Chinese GDM
and independent whole-blood cis-mQTL support in GoDMC. Addresses R6 external validity.
"""
import gzip, json, math, time, urllib.request
from scipy.stats import fisher_exact

BASE = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r13"
EXP = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion"
REPO = "/workspace/GDM_evidence_boundary_repo"

NOVEL = [
    dict(gene="GPR61", rsid="rs41279738", chr="1", pos=109539929, ea="G", oa="T", p_multi=3.40e-8, anc="EUR"),
    dict(gene="RREB1", rsid="rs9379084", chr="6", pos=7231610, ea="G", oa="A", p_multi=3.51e-11, anc="EUR,SAS,AFR"),
    dict(gene="RNF144B", rsid="rs142406759", chr="6", pos=18474036, ea="G", oa="GA", p_multi=4.24e-8, anc="EUR,HIS"),
    dict(gene="RGS17", rsid="rs7767938", chr="6", pos=153046478, ea="C", oa="T", p_multi=4.65e-8, anc="EUR,EAS,SAS"),
    dict(gene="GPSM1", rsid="rs28642213", chr="9", pos=136353630, ea="G", oa="A", p_multi=6.81e-9, anc="EUR,SAS"),
    dict(gene="CDC123", rsid="rs11257655", chr="10", pos=12265895, ea="T", oa="C", p_multi=6.30e-9, anc="EUR,EAS,SAS"),
    dict(gene="SLCO4A1", rsid="rs6122141", chr="20", pos=62642365, ea="C", oa="G", p_multi=3.08e-8, anc="EUR,EAS"),
]


def get(url, retries=5):
    for k in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return json.loads(r.read().decode())
        except Exception:
            if k == retries - 1:
                return {}
            time.sleep(1.5 * (k + 1))


def main():
    rsids = {n["rsid"] for n in NOVEL}
    gu = {}
    with gzip.open(f"{EXP}/GCST90566419_full.tsv.gz", "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            p = line.rstrip("\n").split("\t")
            rs = p[ix["rs_id"]]
            if rs in rsids:
                gu[rs] = dict(ea=p[ix["effect_allele"]].upper(), oa=p[ix["other_allele"]].upper(),
                              beta=float(p[ix["beta"]]), se=float(p[ix["standard_error"]]),
                              eaf=float(p[ix["effect_allele_frequency"]]), p=float(p[ix["p_value"]]))
    print("Gu2025 hits", len(gu), flush=True)
    out = {"question": "Do 7 novel multi-ancestry GDM leads (Nat Commun 2026 Table 1, independent of the 11 Chinese leads) show portability in the Chinese Gu2025 cohort and cis-mQTL support in GoDMC?",
           "source_novel": "Nat Commun 2026, doi:10.1038/s41467-026-73509-y, Table 1 (GenDiP MR-MEGA multi-ancestry maternal GDM)",
           "leads": []}
    for n in NOVEL:
        rs = n["rsid"]
        g = gu.get(rs)
        align = None
        beta_aligned = None
        if g:
            if g["ea"] == n["ea"] and g["oa"] == n["oa"]:
                align = 1; beta_aligned = g["beta"]
            elif g["ea"] == n["oa"] and g["oa"] == n["ea"]:
                align = -1; beta_aligned = -g["beta"]
        d = get(f"http://api.godmc.org.uk/v0.1/assoc_meta/rsid/{rs}")
        assocs = d.get("assoc_meta", [])
        cis = [a for a in assocs if a.get("cistrans") is True]
        gws = [a for a in cis if a.get("pval", 1) < 5e-8]
        best = sorted(cis, key=lambda a: a.get("pval", 1))[0] if cis else None
        row = dict(n, gu2025=g, sign=align, beta_aligned=beta_aligned,
                   nominal_p_lt_05=bool(g and g["p"] < 0.05), gws_p_lt_5e8=bool(g and g["p"] < 5e-8),
                   n_cis=len(cis), n_cis_gws=len(gws),
                   best_cpg=best["cpg"] if best else None, best_mqtl_p=best.get("pval") if best else None)
        out["leads"].append(row)
        print(n["gene"], rs, "GuP", g["p"] if g else None, "beta_al", beta_aligned,
              "cis_gws", len(gws), "bestP", row["best_mqtl_p"], flush=True)
    ev = [r for r in out["leads"] if r["gu2025"] and r["sign"] is not None]
    out["summary"] = {
        "n_novel": len(NOVEL), "n_evaluable_in_Gu2025": len(ev),
        "n_same_direction": sum(1 for r in ev if r["beta_aligned"] > 0),
        "n_nominal_gu": sum(1 for r in ev if r["nominal_p_lt_05"]),
        "n_gws_gu": sum(1 for r in ev if r["gws_p_lt_5e8"]),
        "n_with_cis_gws_mqtl": sum(1 for r in out["leads"] if r["n_cis_gws"] > 0),
        "note": "Gu2025 beta is on the discovery effect allele; novel EA from Nat Commun Table 1. p_multi is MR-MEGA multi-ancestry P, not an independent Chinese P."
    }
    json.dump(out, open(f"{BASE}/R13_external_novel.json", "w"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
