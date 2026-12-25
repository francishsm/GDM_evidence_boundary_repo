#!/usr/bin/env python3
"""R21: GWAS Catalog REST v2 PheWAS of 11 Gu2025 GDM leads.
Purpose: orthogonal pleiotropy profile per lead -> independent external evidence
for the pregnancy-specific vs T2D-shared classification (R18), and for
translation-ranking (R6). Not causal inference; trait-level annotation only.
"""
import json, time, urllib.request, urllib.parse, os

BASE = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'R21_leads_phewas.json')

LEADS = [
    ("rs10758593", "GLIS3", 4292083),
    ("rs2233580", "PAX4", 127253550),
    ("rs35859536", "SLC30A8", 118191475),
    ("rs4148646", "KCNJ11", 17415190),
    ("rs10466351", "MTNR1B", 92697981),
    ("rs10487796", "DGKB", 15063430),
    ("rs9348441", "CDKAL1", 20680678),
    ("rs2882298", "PCSK1", 95727175),
    ("rs6113722", "FOXA2", 22557099),
    ("rs10795945", "NUDT5", 12302607),
    ("rs149336329", "MYO5C", 52587740),
]

# R18 build-corrected classification (R18_classification_fixed.json)
CLASS = {
    "MTNR1B": "pregnancy-specific", "PCSK1": "pregnancy-specific",
    "FOXA2": "undetermined", "PAX4": "undetermined",
}
T2D_SHARED = {"GLIS3", "SLC30A8", "KCNJ11", "DGKB", "CDKAL1", "NUDT5", "MYO5C"}

def fetch(rs, page=0, size=100):
    q = f"{BASE}?rsId={rs}&size={size}&page={page}"
    req = urllib.request.Request(q, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)

def get_links(assoc):
    return assoc.get("_links", {})

results = {}
for rs, gene, pos in LEADS:
    cls = CLASS.get(gene, "T2D-shared" if gene in T2D_SHARED else "unknown")
    rec = {"rsid": rs, "gene": gene, "pos37": pos, "r18_class": cls, "traits": [], "n_assocs": 0}
    try:
        page = 0
        while True:
            d = fetch(rs, page)
            emb = d.get("_embedded", {}).get("associations", [])
            pg = d.get("page", {})
            for a in emb:
                traits = [t.get("efo_trait") for t in a.get("efo_traits", [])]
                study = get_links(a).get("study", {}).get("href", "")
                acc = study.rstrip("/").split("/")[-1] if study else ""
                rec["traits"].append({
                    "p": a.get("p_value"),
                    "beta": a.get("beta"),
                    "efo_traits": traits,
                    "reported_trait": a.get("reported_trait"),
                    "accession": a.get("accession_id", ""),
                    "first_author": a.get("first_author", ""),
                    "pubmed_id": a.get("pubmed_id", ""),
                    "is_gu2025": a.get("accession_id") == "GCST90566419",
                })
            rec["n_assocs"] += len(emb)
            if pg.get("number", 0) + 1 >= pg.get("totalPages", 1) or not emb:
                break
            page += 1
            if page > 20:
                break
            time.sleep(0.4)
        rec["status"] = "OK"
    except Exception as e:
        rec["status"] = f"ERROR: {e}"
    time.sleep(0.4)
    results[rs] = rec
    print(rs, gene, rec["status"], rec["n_assocs"], flush=True)

# keyword-based trait buckets (annotation, not significance)
KW = {
    "glycemia": ["glucose", "glycemic", "fasting plasma glucose", "2-hour", "insulin", "hba1c", "glycated"],
    "t2d": ["type 2 diabetes", "type 1 diabetes", "diabetes"],
    "birth_outcome": ["birth weight", "birth length", "gestational", "placental", "fetal growth"],
    "pregnancy": ["preeclampsia", "pre-eclampsia", "pregnancy", "preterm", "placenta"],
    "anthropometric": ["body mass", "obesity", "waist", "height", "weight change"],
}
for rs, rec in results.items():
    buckets = {}
    all_traits = []
    for t in rec["traits"]:
        for tr in t["efo_traits"]:
            all_traits.append(tr.lower())
    for b, kws in KW.items():
        hits = sorted({tr for tr in all_traits if any(k in tr for k in kws)})
        buckets[b] = hits
    rec["trait_buckets"] = buckets
    rec["n_distinct_traits"] = len(set(all_traits))

out = {"method": "GWAS Catalog REST v2 associations lookup by rsId; EFO trait keyword bucketing; "
        "annotation-level pleiotropy profile for R18 classification orthogonality and R6 translation context. "
        "Not significance testing; not independent replication.",
       "generated": time.strftime("%Y-%m-%d"),
       "leads": results}
with open(OUT, "w") as f:
    json.dump(out, f, ensure_ascii=False, indent=1)
print("saved", OUT)
