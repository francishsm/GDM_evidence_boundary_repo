#!/usr/bin/env python3
"""R71: deCODE NUDT5 full-region pQTL x discovery GDM coloc preparation.
Strict r64c conventions: rsid join, allele alignment (complement-aware),
palindrome exclusion (A/T or C/G, MAF 0.42-0.58), LD overlap filter,
min-p signal presence pre-check. Input = locally extracted deCODE region TSV.
"""
import csv, os

ART = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000"
DISC = f"{ART}/orthocoloc/gwas_regions/NUDT5.tsv"
LD = f"{ART}/orthocoloc/ld_NUDT5.csv"
DEC = "/root/uploads/1798186977052459809-NUDT5_region_extract.tsv"
OUT = f"{ART}/orthocoloc/aligned4_NUDT5.tsv"
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

disc = {}
with open(DISC) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        disc[r["rsid"]] = r
lo = min(int(r["pos"]) for r in disc.values()) - 100_000
hi = max(int(r["pos"]) for r in disc.values()) + 100_000

ld_ids = None
if os.path.exists(LD):
    first = next(csv.reader(open(LD)))
    ld_ids = set(t.strip().strip('"') for t in first if t.strip())

rows = []
n_dec = 0
with open(DEC) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        n_dec += 1
        rs = r["rsids"].strip()
        if rs not in disc:
            continue
        pos = int(r["Pos"])
        if not (lo <= pos <= hi):
            continue
        g = disc[rs]
        ea = r["effectAllele"].upper(); nea = r["otherAllele"].upper()
        gea = g["alt"].upper(); goa = g["ref"].upper()
        flip = 0
        if ea == gea: flip = 1
        elif ea == goa: flip = -1
        elif COMP.get(ea) == gea: flip = 1
        elif COMP.get(ea) == goa: flip = -1
        if flip == 0:
            continue
        amb = 0
        if ea in COMP and COMP[ea] == nea:
            dec_maf = float(r["ImpMAF"]) if r["ImpMAF"] not in ("", "NA") else None
            if dec_maf is not None and 0.42 <= dec_maf <= 0.58:
                amb = 1
        rows.append(dict(snp=rs, gwas_p=float(g["pvalue"]), gwas_eaf=float(g["eaf"]),
                         gwas_beta=float(g["beta"]), gwas_se=float(g["se"]),
                         eqtl_p=float(r["Pval"]), eqtl_beta=float(r["Beta"]),
                         eqtl_se=float(r["SE"]), eqtl_n=float(r["N"]),
                         dec_eaf=float(r["ImpMAF"]) if r["ImpMAF"] not in ("", "NA") else "",
                         flip=flip, amb=amb))

print(f"[prep] decode rows={n_dec}, bounds={lo}-{hi}, allele-matched={len(rows)}")
keep = [x for x in rows if x["amb"] == 0]
print(f"[palindrome] excluded {len(rows)-len(keep)}")
if ld_ids:
    ov = sum(1 for x in keep if x["snp"] in ld_ids)
    print(f"[ld] reference overlap {ov}/{len(keep)} with ld_NUDT5.csv ({len(ld_ids)} ids); "
          "P-value-mode coloc.abf does not use LD, keeping full region (no subset selection)")
with open(OUT, "w") as f:
    f.write("snp\tgwas_p\tgwas_eaf\tgwas_beta\tgwas_se\teqtl_p\teqtl_beta\teqtl_se\teqtl_n\tdec_eaf\tflip\n")
    for x in keep:
        f.write(f"{x['snp']}\t{x['gwas_p']}\t{x['gwas_eaf']}\t{x['gwas_beta']}\t{x['gwas_se']}\t"
                f"{x['eqtl_p']}\t{x['eqtl_beta']}\t{x['eqtl_se']}\t{x['eqtl_n']}\t{x['dec_eaf']}\t{x['flip']}\n")
print("[written]", OUT, len(keep))
if keep:
    print("[min-p] discovery=", min(x["gwas_p"] for x in keep),
          " decode_pQTL=", min(x["eqtl_p"] for x in keep))
