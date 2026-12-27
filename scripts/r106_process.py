#!/usr/bin/env python3.11
"""R106 (P2-G7): Liu 2026 same-cohort phenome fingerprint, R75 unfrozen.
For each of the 34 pregnancy phenotypes (GCST90837213-246, PMID 42509370),
extract the 11 discovery-GDM lead variants, align to discovery EA, and compute
the same-cohort fingerprint per phenotype (n matched, direction concordance,
Spearman rho vs discovery beta)."""
import csv, gzip, json, math, os, statistics

ART = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000"
DST = f"{ART}/r106_liu34"
LIU = f"{ART}/liu2026_chinese_gestation"
leads = json.load(open("/tmp/leads11.json"))
meta = json.load(open("/tmp/liu34.json"))

def spearman(a, b):
    n = len(a)
    if n < 3: return None
    ra = {v: i for i, v in enumerate(sorted(range(n), key=lambda i: a[i]))}
    rb = {v: i for i, v in enumerate(sorted(range(n), key=lambda i: b[i]))}
    da = [ra[i] - rb[i] for i in range(n)]
    return 1 - 6 * sum(d * d for d in da) / (n * (n * n - 1))

def extract(path, acc):
    """Stream the gz, keep rows whose rs_id is one of the 11 leads."""
    want = {r: info for r, info in leads.items()}
    hits = {}
    with gzip.open(path, "rt") as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = rd.fieldnames
        rscol = "rs_id" if "rs_id" in (cols or []) else ("rs" if "rs" in (cols or []) else "rsid")
        for row in rd:
            rs = row.get(rscol, "")
            if rs in want:
                hits[rs] = row
    return cols, hits

def aligned_beta(row, disc_ea, disc_oa):
    ea = row.get("effect_allele") or row.get("ea") or ""
    oa = row.get("other_allele") or row.get("oa") or ""
    beta = row.get("beta") or row.get("beta_aligned") or ""
    try: beta = float(beta)
    except Exception: return None, "MISSING"
    if ea.upper() == disc_ea.upper(): return beta, "OK"
    if ea.upper() == disc_oa.upper(): return -beta, "FLIP"
    return beta, "MISMATCH"

results = []
for m in meta:
    acc = m["acc"]
    # local path preference: r106 dir, then liu2026 dir
    path = None
    for cand in (f"{DST}/{acc}.tsv.gz", f"{LIU}/{acc}.tsv.gz"):
        if os.path.exists(cand) and os.path.getsize(cand) > 1e6:
            path = cand; break
    if not path:
        results.append(dict(accession=acc, phenotype=m["trait"], status="file_missing")); continue
    try:
        cols, hits = extract(path, acc)
    except Exception as e:
        results.append(dict(accession=acc, phenotype=m["trait"], status=f"parse_error:{e}")); continue
    rows = []
    for rs, info in leads.items():
        row = hits.get(rs)
        if row is None:
            rows.append(dict(rs=rs, status="absent")); continue
        b, al = aligned_beta(row, info["ea"], info["oa"])
        rows.append(dict(rs=rs, status=al, beta=b, p=row.get("p_value") or row.get("p") or "",
                         n=row.get("n") or row.get("n_samples") or ""))
    ok = [r for r in rows if r["status"] in ("OK", "FLIP")]
    disc = [leads[r["rs"]]["beta"] for r in ok]
    ali = [r["beta"] for r in ok]
    same = sum(1 for a, b in zip(disc, ali) if a * b > 0)
    rho = spearman(disc, ali)
    nom = sum(1 for r in ok if r["p"] and float(r["p"]) < 0.05)
    results.append(dict(accession=acc, phenotype=m["trait"], n_leads_11=len(leads),
                        n_matched=len(ok), n_same_direction=same, n_nominal=nom,
                        spearman_rho=round(rho, 4) if rho else None,
                        rows=rows, cols=cols))
    print(acc, m["trait"][:44], "| matched", len(ok), "/11 | same dir", same, "| nominal", nom, "| rho", rho)

json.dump(results, open(f"{DST}/r106_fingerprint_34phenotypes.json", "w"), ensure_ascii=False, indent=1)
# summary
sd = [r for r in results if isinstance(r.get("n_matched"), int)]
print("\nSUMMARY: phenotypes", len(sd),
      "| median matched", statistics.median([r["n_matched"] for r in sd]) if sd else None,
      "| phenotypes with >=8 matched & same-dir >= 6:", sum(1 for r in sd if r["n_matched"] >= 8 and r["n_same_direction"] >= 6))
