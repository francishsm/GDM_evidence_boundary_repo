#!/usr/bin/env python3
"""R93/P1-6: Liu 2026 five-phenotype minimal fingerprint at the 11 GDM leads.
Same-cohort internal consistency ONLY (shares NIPT framework with Gu 2025 discovery);
explicitly NOT an independent replication and NOT causal inference.
"""
import gzip, json, csv, os, math

BASE = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/liu2026_chinese_gestation"
REG = "/workspace/GDM_evidence_boundary_repo/results/R12_gendip_replication.json"
OUT = "/workspace/GDM_evidence_boundary_repo/results/r93_liu_fingerprint.tsv"

PHEN = {
    "GCST90837223": "birth_weight",
    "GCST90837224": "pregnancy_BMI",
    "GCST90837241": "fasting_plasma_glucose",
    "GCST90837243": "GDM_same_cohort",
    "GCST90837246": "HbA1c_pregnancy",
}

d = json.load(open(REG))
leads = []
for L in d["leads"]:
    leads.append({
        "gene": L["gene"], "rsid": L["rsid"], "chr": str(L["chr"]),
        "pos": int(L["pos"]), "ea": L["discovery"]["ea"], "oa": L["discovery"]["oa"],
        "beta": float(L["discovery"]["beta"]), "se": float(L["discovery"]["se"]),
        "eaf": float(L["discovery"]["eaf"]), "p": float(L["discovery"]["p"]),
    })
by_rsid = {x["rsid"]: x for x in leads}
print("leads", len(leads), "rsids", list(by_rsid))

rows = []
found = {k: set() for k in PHEN}
for acc, phen in PHEN.items():
    fp = os.path.join(BASE, acc + ".tsv.gz")
    with gzip.open(fp, "rt") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        for r in rdr:
            rs = r.get("SNP", "")
            if rs in by_rsid:
                L = by_rsid[rs]
                found[acc].add(rs)
                ea, oa = r["effect_allele"].upper(), r["other_allele"].upper()
                if ea == L["ea"] and oa == L["oa"]:
                    sign, al = 1, "OK"
                elif ea == L["oa"] and oa == L["ea"]:
                    sign, al = -1, "FLIP"
                else:
                    sign, al = None, "ALLELE_MISMATCH"
                beta = float(r["beta"]) if sign is not None else None
                rows.append({
                    "accession": acc, "phenotype": phen, "gene": L["gene"], "rsid": rs,
                    "chr": L["chr"], "pos": L["pos"],
                    "li_ea": ea, "li_oa": oa, "discovery_ea": L["ea"], "discovery_oa": L["oa"],
                    "alignment": al, "sign": sign,
                    "beta_raw": beta, "beta_aligned": (sign * beta) if beta is not None else None,
                    "se": float(r["standard_error"]), "eaf": float(r["effect_allele_frequency"]),
                    "p": float(r["p_value"]), "N": int(r["N"]),
                    "discovery_beta": L["beta"], "discovery_p": L["p"],
                })
    print(acc, phen, "found", len(found[acc]), "/", len(leads), flush=True)

with open(OUT, "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader(); w.writerows(rows)
print("wrote", OUT, "rows", len(rows))

# summary
from collections import defaultdict
summ = {}
for acc, phen in PHEN.items():
    sub = [r for r in rows if r["accession"] == acc and r["beta_aligned"] is not None]
    same = sum(1 for r in sub if (r["beta_aligned"] > 0) == (r["discovery_beta"] > 0))
    nom = sum(1 for r in sub if r["p"] < 0.05)
    gws = sum(1 for r in sub if r["p"] < 5e-8)
    summ[phen] = {"accession": acc, "n_eval": len(sub), "same_direction": same,
                  "nominal_p": nom, "gws_p": gws,
                  "rsids": sorted(found[acc])}
    print(phen, "eval", len(sub), "same", same, "nom", nom, "gws", gws)

json.dump({"phenotypes": summ, "n_rows": len(rows),
           "boundary": "Same-cohort internal consistency (Liu 2026 NIPT framework overlaps Gu 2025 discovery); NOT independent replication, NOT causal inference."},
          open("/workspace/GDM_evidence_boundary_repo/results/R93_liu_fingerprint_summary.json", "w"),
          indent=1, ensure_ascii=False)
