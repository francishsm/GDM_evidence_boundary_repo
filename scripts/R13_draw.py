# -*- coding: utf-8 -*-
"""R13 figures: AO innovation audit & rare data map; AP tissue-layer evidence; AQ external novel-lead validation."""
import json, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

D = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r13"
OUT = "/workspace"
plt.rcParams.update({"font.size": 8.5, "font.family": "DejaVu Sans", "axes.grid": False})
C = {"blue": "#2563eb", "orange": "#ea580c", "green": "#059669", "red": "#dc2626",
     "gray": "#64748b", "light": "#f1f5f9", "dark": "#0f172a"}

qt = json.load(open(f"{D}/R13_pregnancy_qt.json"))
gm = json.load(open(f"{D}/R13_godmc_mqtl.json"))
nv = json.load(open(f"{D}/R13_external_novel.json"))

# ---------- AO: innovation audit + rare data map ----------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6.2), gridspec_kw={"width_ratios": [1.05, 1]})
ax1.axis("off"); ax1.set_title("A. Innovation audit of the previous proposal", fontsize=11, fontweight="bold", pad=12)
rows = [
    ("Proposal: beta-difference z as a\nreusable overlap-detection method", "REJECTED", C["red"]),
    ("Chen et al. EJHG 2017:\nlambda_meta = (b1-b2)^2/(se1^2+se2^2)", "Prior art", C["gray"]),
    ("LeBlanc et al. BMC Genomics 2018:\nsample-overlap decorrelation", "Prior art", C["gray"]),
    ("Front Genet 2026: delta-zscore with\nlow-LD rho covariance correction", "Prior art", C["gray"]),
    ("Bulik-Sullivan 2015 bivariate LDSC\nintercept / GNOVA / MiXeR", "Prior art", C["gray"]),
    ("=> Downgrade to standard QC usage;\nNOT a methodological novelty", "Action", C["blue"]),
]
y = 0.94
for txt, tag, col in rows:
    ax1.add_patch(Rectangle((0.02, y - 0.12), 0.96, 0.125, facecolor=C["light"] if col == C["gray"] else "#fff7ed",
                            edgecolor=col, linewidth=1.0, transform=ax1.transAxes))
    ax1.text(0.04, y - 0.055, txt, transform=ax1.transAxes, va="center", fontsize=8.2, color=C["dark"])
    ax1.text(0.96, y - 0.055, tag, transform=ax1.transAxes, va="center", ha="right", fontsize=8,
             fontweight="bold", color=col)
    y -= 0.155
ax1.set_xlim(0, 1); ax1.set_ylim(0, 1)

ax2.axis("off"); ax2.set_title("B. Rare data angles -> vulnerability repair map", fontsize=11, fontweight="bold", pad=12)
rows2 = [
    ("GenDiP pregnancy quantitative traits\nFPG/1hG/2hG/HbA1c x EAS/EUR (8 files)", "R1/R4/R6", "pregnancy-specific\nindependent phenotype layer", C["blue"]),
    ("GoDMC cis-mQTL API\nwhole blood, n=27,229, 35 cohorts", "R1/R4", "independent molecular layer\n(tissue contrast vs placenta)", C["green"]),
    ("Nat Commun 2026 Table 1\n7 novel multi-ancestry GDM leads", "R6", "true external test set\nindependent discovery", C["orange"]),
    ("GenDiP multi-ancestry GDM\nGCST90861010 (SAS/AFR/HIS)", "N2 (new)", "906 MB non-tabix; EBI 502\n-> honestly degraded", C["gray"]),
    ("UQ eSpace / PACE / Roadmap DNase", "R4", "login / bot-wall / 443 MB\n-> honestly degraded", C["gray"]),
]
y = 0.93
for txt,漏洞, note, col in rows2:
    ax2.add_patch(Rectangle((0.02, y - 0.145), 0.96, 0.155, facecolor=C["light"], edgecolor=col,
                            linewidth=1.1, transform=ax2.transAxes))
    ax2.text(0.04, y - 0.045, txt, transform=ax2.transAxes, va="center", fontsize=8.0, color=C["dark"])
    ax2.text(0.04, y - 0.112, note, transform=ax2.transAxes, va="center", fontsize=7.3, color=C["gray"])
    ax2.text(0.96, y - 0.075, 漏洞, transform=ax2.transAxes, va="center", ha="right", fontsize=8.2,
             fontweight="bold", color=col)
    y -= 0.185
ax2.set_xlim(0, 1); ax2.set_ylim(0, 1)
plt.tight_layout()
plt.savefig(f"{OUT}/思路AO_创新性核实与罕见数据源.png", dpi=200)
plt.close()

# ---------- AP: tissue-layer evidence ----------
traits = ["FPG_EAS", "FPG_EUR", "OGTT1h_EAS", "OGTT1h_EUR", "OGTT2h_EAS", "OGTT2h_EUR", "HbA1c_EAS", "HbA1c_EUR"]
genes = [r["gene"] for r in qt["leads"]]
mat = np.full((len(genes), len(traits)), np.nan)
for i, r in enumerate(qt["leads"]):
    for j, t in enumerate(traits):
        x = r["traits"].get(t, {})
        if x.get("status") == "OK":
            mat[i, j] = 1 if x["same_direction"] else -1
            if not x["nominal_p_lt_05"]:
                mat[i, j] = 0.35 if x["same_direction"] else -0.35
fig, (ax, ax2) = plt.subplots(2, 1, figsize=(12.5, 8.5), gridspec_kw={"height_ratios": [1.5, 1]})
cmap = plt.cm.RdBu_r
im = ax.imshow(mat, cmap=cmap, vmin=-1, vmax=1, aspect="auto")
ax.set_xticks(range(len(traits))); ax.set_xticklabels(traits, rotation=30, ha="right", fontsize=8.5)
ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontsize=8.5)
for i in range(len(genes)):
    for j in range(len(traits)):
        v = mat[i, j]
        if np.isnan(v):
            ax.text(j, i, "NA", ha="center", va="center", fontsize=7, color="#94a3b8")
        else:
            ax.text(j, i, "+" if v > 0.5 else ("-" if v < -0.5 else ("~" if v > 0 else "x")),
                    ha="center", va="center", fontsize=9, fontweight="bold",
                    color="white" if abs(v) > 0.8 else C["dark"])
ax.set_title("A. GenDiP pregnancy quantitative traits: direction concordance with 11 Chinese GDM leads",
             fontsize=10.5, fontweight="bold", pad=10)
ax.set_ylabel("GDM lead gene")
cb = plt.colorbar(im, ax=ax, fraction=0.02, pad=0.01)
cb.set_label("+1 = same direction (P<0.05); ~ = same dir NS; - / x = opposite", fontsize=7.5)

# bottom: tissue-layer contrast
labels = ["Placenta: prior-independent\nBF4/BF3 > 1 (R11)", "Placenta: PLOS eQTL/mQTL\nhit among 11 leads (R12)",
          "Blood: GoDMC cis-mQTL\nGWS among 11 leads (R13)", "Blood: GoDMC cis-mQTL\nGWS among 7 novel leads (R13)"]
nums = [0, 0, gm["summary"]["n_with_cis_gws"], nv["summary"]["n_with_cis_gws_mqtl"]]
dens = [7, 11, 11, 7]
cols = [C["gray"], C["gray"], C["green"], C["green"]]
bars = ax2.bar(range(len(labels)), nums, color=cols, width=0.55)
for b, n, d in zip(bars, nums, dens):
    ax2.text(b.get_x() + b.get_width()/2, n + 0.25, f"{n}/{d}", ha="center", fontsize=10, fontweight="bold")
ax2.set_xticks(range(len(labels))); ax2.set_xticklabels(labels, fontsize=8.2)
ax2.set_ylabel("Loci with support")
ax2.set_ylim(0, 12.5)
ax2.set_title("B. Tissue-layer contrast: whole-blood methylation signal is pervasive, placental molecular support is scarce",
              fontsize=10, fontweight="bold", pad=10)
ax2.grid(axis="y", alpha=0.3)
plt.tight_layout()
plt.savefig(f"{OUT}/思路AP_妊娠期数量性状与组织分层证据.png", dpi=200)
plt.close()

# ---------- AQ: external novel-lead validation ----------
nov = nv["leads"]
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw={"width_ratios": [1.3, 1]})
ys = np.arange(len(nov))[::-1]
for y, r in zip(ys, nov):
    g = r["gu2025"]
    if g and r["sign"] is not None:
        b, se, p = r["beta_aligned"], g["se"], g["p"]
        ax.errorbar(b, y, xerr=1.96*se, fmt="o", color=C["blue"] if p < 0.05 else C["gray"],
                    capsize=3, markersize=6)
        ax.text(b + 1.96*se + 0.012, y, f"P={p:.2g}", va="center", fontsize=7.5)
    else:
        ax.text(0, y, "not in Gu2025", va="center", ha="center", fontsize=7.5, color="#94a3b8")
ax.axvline(0, color=C["dark"], linewidth=0.8, linestyle="--")
ax.set_yticks(ys); ax.set_yticklabels([r["gene"] + " (" + r["rsid"] + ")" for r in nov], fontsize=8.2)
ax.set_xlabel("Gu2025 Chinese GDM beta (aligned to multi-ancestry risk allele, 95% CI)")
ax.set_title("A. 7 novel multi-ancestry GDM leads in Chinese cohort", fontsize=10, fontweight="bold")
ax.grid(axis="x", alpha=0.3)
ax2.axis("off")
ax2.set_title("B. GoDMC whole-blood cis-mQTL support", fontsize=10, fontweight="bold")
y = 0.92
for r in nov:
    ax2.text(0.05, y, f"{r['gene']}: {r['n_cis_gws']} GWS cis-mQTL", fontsize=8.5, color=C["dark"])
    bp = r["best_mqtl_p"]
    ax2.text(0.95, y, f"best P={'<1e-300' if bp == 0 else format(bp, '.1e')}" if bp is not None else "none",
             fontsize=8, ha="right", color=C["green"] if r["n_cis_gws"] else C["gray"])
    y -= 0.115
ax2.text(0.05, 0.04, f"Summary: {nv['summary']['n_with_cis_gws_mqtl']}/7 novel leads with GWS cis-mQTL;\n"
                      f"{nv['summary']['n_nominal_gu']}/{nv['summary']['n_evaluable_in_Gu2025']} nominally replicate in Gu2025",
         fontsize=8.2, fontweight="bold", color=C["blue"])
plt.tight_layout()
plt.savefig(f"{OUT}/思路AQ_独立新位点外部验证.png", dpi=200)
plt.close()
print("figures done")
