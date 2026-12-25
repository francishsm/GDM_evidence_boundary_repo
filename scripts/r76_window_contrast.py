#!/usr/bin/env python3
"""R76: same-source window/credible-set subset-selection contrast for NUDT5.
Fixed inputs: one deCODE NUDT5 full-region derived file (md5 bbf642...) and the
same discovery GDM region file. Only the SNP selection/window rule varies.
All windows use identical allele alignment and palindrome exclusion as R71.
"""
import csv, json, os

ART = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"
DEC = "/root/uploads/1798198877696121838-NUDT5_region_extract.tsv"
DISC = f"{ART}/gwas_regions/NUDT5.tsv"
OUT = f"{ART}/r76_windows"
os.makedirs(OUT, exist_ok=True)
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

disc = {r["rsid"]: r for r in csv.DictReader(open(DISC), delimiter="\t")}
dlo = min(int(r["pos"]) for r in disc.values())
dhi = max(int(r["pos"]) for r in disc.values())
w1_lo, w1_hi = dlo - 100_000, dhi + 100_000
gdm_lead_pos = 12260608   # rs10795945, discovery lead in NUDT5
pqtl_lead_pos = 12159177  # rs7099650, deCODE sentinel pQTL lead

def allele_flip(dea, doa, gea, goa):
    dea, doa, gea, goa = dea.upper(), doa.upper(), gea.upper(), goa.upper()
    if dea == gea and doa == goa: return 1
    if dea == goa and doa == gea: return -1
    if COMP.get(dea) == gea and COMP.get(doa) == goa: return 1
    if COMP.get(dea) == goa and COMP.get(doa) == gea: return -1
    return 0

rows = []
with open(DEC) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        rs = r["rsids"].strip()
        if rs not in disc or "," in rs or rs == "NA":
            continue
        g = disc[rs]
        dea, doa = r["effectAllele"], r["otherAllele"]
        flip = allele_flip(dea, doa, g["alt"], g["ref"])
        if flip == 0:
            continue
        maf = float(r["ImpMAF"]) if r["ImpMAF"] not in ("", "NA") else None
        amb = (dea.upper() in COMP and COMP[dea.upper()] == doa.upper()
               and maf is not None and 0.42 <= maf <= 0.58)
        pos = int(r["Pos"])
        rows.append(dict(snp=rs, pos=pos,
                         gwas_p=float(g["pvalue"]), gwas_eaf=float(g["eaf"]),
                         pqtl_p=float(r["Pval"]), pqtl_maf=maf if maf is not None else "",
                         amb=amb))

windows = {
  "W0_decode_full_2mb":      lambda x: 11165328 <= x["pos"] <= 13196127,
  "W1_discovery_pm100kb":    lambda x: w1_lo <= x["pos"] <= w1_hi,
  "W2_pqtl_p_lt_1e6":        lambda x: x["pqtl_p"] < 1e-6,
  "W3_pqtl_lead_pm50kb":     lambda x: abs(x["pos"] - pqtl_lead_pos) <= 50_000,
  "W4_gdm_lead_pm50kb":      lambda x: abs(x["pos"] - gdm_lead_pos) <= 50_000,
  "W5_pqtl_top1pct":         lambda x: x["pqtl_p"] < 1e-10,
}
summary = {}
for name, fn in windows.items():
    sel = [x for x in rows if fn(x) and not x["amb"]]
    p = f"{OUT}/{name}.tsv"
    with open(p, "w") as f:
        f.write("snp\tpos\tgwas_p\tgwas_eaf\tpqtl_p\tpqtl_maf\n")
        for x in sorted(sel, key=lambda z: z["pos"]):
            f.write(f"{x['snp']}\t{x['pos']}\t{x['gwas_p']}\t{x['gwas_eaf']}\t"
                    f"{x['pqtl_p']}\t{x['pqtl_maf']}\n")
    summary[name] = dict(
        n_aligned_raw=sum(1 for x in rows if fn(x)),
        n_after_palindrome_exclusion=len(sel),
        min_gwas_p=min((x["gwas_p"] for x in sel), default=None),
        min_pqtl_p=min((x["pqtl_p"] for x in sel), default=None),
        file=p)
    print(name, "raw", summary[name]["n_aligned_raw"], "kept", len(sel),
          "min_gwas_p", summary[name]["min_gwas_p"], "min_pqtl_p", summary[name]["min_pqtl_p"])
json.dump(summary, open(f"{OUT}/window_summary.json", "w"), indent=1)
