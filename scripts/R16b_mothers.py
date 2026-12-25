#!/usr/bin/env python3
"""R16b: Lead-level allele-aware lookup in deCODE Juliusdottir maternal-effect
birthweight GWAS (Birthweight_offspring_mothers2021.gz, processed locally by user),
aligned onto Gu2025 discovery effect allele with the EXACT R16 convention.
Cross-checked against EGG Warrington 2019 maternal-effect (R14) and fetal-effect (R16).
Descriptive concordance only -- NOT causal inference, NOT independent GDM replication.
"""
import csv, gzip, json, math
from scipy import stats

ART = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000"
REPO = "/workspace/GDM_evidence_boundary_repo"
UP = "/root/uploads"
LOOKUP = f"{UP}/1798186977214894468-mothers_lead_lookup.tsv"
EGG_MAT = f"{ART}/egg_maternal_effect_NG2019.txt.gz"

leads = json.load(open(f"{REPO}/results/R12_gendip_replication.json"))["leads"]
r16 = json.load(open(f"{REPO}/results/R16_fetal_vs_maternal.json"))
r16_by_rs = {r["rsid"]: r for r in r16["rows"]}

# 1. parse deCODE mothers lead lookup
mom = {}
with open(LOOKUP) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row["Found"] == "YES":
            mom[row["Query"]] = dict(
                rsid=row["rsID"], a0=row["A0"].upper(), a1=row["A1"].upper(),
                beta_a1=float(row["Beta-A1"]), p=float(row["P"]),
                is_frq=row["IS-frq"], egg_frq=row["EGG-frq"], i2=row["I2"], p_het=row["P-het"])

# 2. parse EGG maternal-effect file (downloaded 370MB) for independent cross-check
egg_leads = {l["rsid"] for l in leads}
egg_mat = {}
with gzip.open(EGG_MAT, "rt", errors="replace") as f:
    hdr = f.readline().split()
    ix = {c.strip(): i for i, c in enumerate(hdr)}
    for line in f:
        p = line.split()
        if len(p) <= max(ix.values()):
            continue
        rs = p[ix["RSID"]]
        if rs in egg_leads:
            egg_mat[rs] = dict(ea=p[ix["ea"]].upper(), beta=float(p[ix["beta"]]),
                               se=float(p[ix["se"]]), p=float(p[ix["p"]]))
print("EGG maternal hits:", len(egg_mat), "/", len(egg_leads), flush=True)

def z_from_p_beta(p, beta):
    """Recover |z| from two-sided Wald p; sign from beta."""
    if p <= 0 or p >= 1:
        return float("nan")
    zabs = -stats.norm.ppf(p / 2.0)
    return math.copysign(zabs, beta)

rows = []
for l in leads:
    rs = l["rsid"]
    d = l["discovery"]
    ea, oa = d["ea"].upper(), d["oa"].upper()
    m = mom.get(rs)
    r = dict(gene=l["gene"], rsid=rs, disc_ea=ea, disc_beta=d["beta"], disc_se=d["se"], disc_p=d["p"])
    f16 = r16_by_rs.get(rs, {})
    r["fetal_aligned_beta"] = f16.get("beta_aligned")
    r["fetal_p"] = f16.get("fetal_p")
    if m is None:
        r.update(status="NOT_FOUND", mothers_status="NOT_IN_FILE")
    else:
        if m["a1"] == ea and m["a0"] == oa:
            sign = 1
        elif m["a1"] == oa and m["a0"] == ea:
            sign = -1
        else:
            sign = None
        if sign is None:
            r.update(status="ALLELE_MISMATCH", mothers_status="ALLELE_MISMATCH",
                     mothers_a0=m["a0"], mothers_a1=m["a1"])
        else:
            ba = sign * m["beta_a1"]
            za = z_from_p_beta(m["p"], ba)
            r.update(status="OK", sign=sign, mothers_a1=m["a1"],
                     mothers_beta_a1=m["beta_a1"], mothers_p=m["p"],
                     beta_aligned=ba, z_mothers=za,
                     same_direction=(ba * d["beta"] > 0), nominal=(m["p"] < 0.05))
    e = egg_mat.get(rs)
    if e:
        s = 1 if e["ea"] == ea else (-1 if e["ea"] == oa else None)
        r["egg_mat_aligned_beta"] = (s * e["beta"]) if s else None
        r["egg_mat_z"] = ((s * e["beta"]) / e["se"]) if s else None
        r["egg_mat_p"] = e["p"]
    rows.append(r)

ok = [r for r in rows if r["status"] == "OK"]
ndir = sum(r["same_direction"] for r in ok)
nnom = sum(r["nominal"] for r in ok)
bd = stats.binomtest(ndir, len(ok), 0.5, alternative="two-sided").pvalue
bn = stats.binomtest(nnom, len(ok), 0.05, alternative="greater").pvalue
zds = [r["disc_beta"] / r["disc_se"] for r in ok]
zm = [r["z_mothers"] for r in ok]
rho = stats.spearmanr(zds, zm)
# paired |z| mothers vs fetal on shared leads
paired = [(r["z_mothers"], r["fetal_aligned_beta"], r["fetal_p"]) for r in ok if r.get("fetal_aligned_beta") is not None]
zf = [z_from_p_beta(r["fetal_p"], r["fetal_aligned_beta"]) for _, _, _ in paired]
zm_p = [a for a, _, _ in paired]
wil = stats.wilcoxon([abs(a) for a in zm_p], [abs(b) for b in zf]) if paired else None
# sign concordance of nominal mothers hits
nom = [r for r in ok if r["nominal"]]
# EGG maternal cross-check
eok = [r for r in rows if r.get("egg_mat_z") is not None]
rho_egg = stats.spearmanr([r["disc_beta"] / r["disc_se"] for r in eok], [r["egg_mat_z"] for r in eok])

summary = dict(
    n_total=len(leads), n_ok=len(ok), n_same_direction=ndir,
    direction_binom_p=bd, n_nominal=nnom, nominal_binom_p=bn,
    nominal_same_direction=sum(r["same_direction"] for r in nom),
    spearman_rho_mothers=rho.statistic, spearman_p_mothers=rho.pvalue,
    egg_mat_n=len(eok), egg_mat_spearman_rho=rho_egg.statistic, egg_mat_spearman_p=rho_egg.pvalue,
    n_paired_mothers_fetal=len(paired), wilcoxon_absz_p=(wil.pvalue if wil else None),
    fetal_n_same_direction=r16["summary"]["n_same_direction"],
    fetal_spearman_rho=r16["summary"]["spearman_rho_fetal"])
out = dict(
    method="R16b: Lead-level allele-aware lookup in deCODE Juliusdottir maternal-effect "
           "offspring birthweight GWAS (Birthweight_offspring_mothers2021.gz, local extraction "
           "verified md5 63bfb858b3e3be21e22653342d914aad, gzip PASS); sign alignment onto "
           "Gu2025 discovery effect allele using the exact R16/R12 convention; EGG Warrington "
           "2019 maternal-effect GWAS used as independent cross-check. Descriptive directional "
           "concordance only -- NOT causal inference, NOT independent GDM replication.",
    source="deCODE Birthweight_offspring_mothers2021.gz (627675247 bytes) + EGG "
           "Maternal_Effect_European_meta_NG2019.txt.gz",
    summary=summary, rows=rows)
json.dump(out, open(f"{REPO}/results/R16b_mothers_directionality.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
for r in rows:
    print(f"  {r['gene']:8s} {r['rsid']:12s} {r['status']:16s} "
          f"disc={r['disc_beta']:+.4f} mom={r.get('beta_aligned', float('nan')):+.4f} "
          f"P={r.get('mothers_p', float('nan')):.3g} dir={r.get('same_direction')} "
          f"nom={r.get('nominal')} egg_mat_z={r.get('egg_mat_z', float('nan')):+.2f}")
