# -*- coding: utf-8 -*-
"""R14 figures: AR ENCODE placental epigenome & Hi-C target reassignment; AS EGG maternal-fetal external validity."""
import json, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

D = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r14"
OUT = "/workspace"
plt.rcParams.update({"font.size": 8.5, "font.family": "DejaVu Sans", "axes.grid": False})
C = {"blue": "#2563eb", "orange": "#ea580c", "green": "#059669", "red": "#dc2626",
     "gray": "#64748b", "light": "#f1f5f9", "dark": "#0f172a"}

chrom = json.load(open(f"{D}/R14_encode_chromatin.json"))
sym = json.load(open(f"{D}/R14_ensg_symbols.json"))
egg = json.load(open(f"{D}/R14_egg_cross_trait.json"))
rank = {r["gene"]: r["score"] for r in json.load(open("/workspace/GDM_evidence_boundary_repo/results/drug_priority_results.json"))["ranking"]}

# ---------- AR ----------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 6.4), gridspec_kw={"width_ratios": [1.05, 1]})
leads = chrom["leads"]
names = [r["gene"] for r in leads]
y = np.arange(len(names))
act = []
for r in leads:
    m = r["marks"]
    hits = [k for k in ["H3K27ac_1", "H3K4me3_1", "H3K4me3_2"] if m.get(k) and m[k]["dist"] <= 2000]
    act.append(hits)
for i, (r, hits) in enumerate(zip(leads, act)):
    col = C["green"] if hits else C["gray"]
    ax1.barh(i, 1, height=0.62, color=col, alpha=0.85)
    dmin = min([r["marks"][k]["dist"] for k in ["H3K27ac_1", "H3K4me3_1", "H3K4me3_2"]
                if r["marks"].get(k)], default=None)
    lbl = ",".join(h.replace("_1", "").replace("_2", "") for h in hits) if hits else ("no peak <=2kb" if dmin is None else f"nearest {dmin/1000:.1f}kb")
    ax1.text(1.03, i, lbl, va="center", fontsize=7.6, color=C["dark"])
ax1.set_yticks(y); ax1.set_yticklabels(names); ax1.invert_yaxis()
ax1.set_xlim(0, 1.95); ax1.set_xticks([])
ax1.set_title("A. ENCODE4 placental chromatin marks at 11 GDM leads (+/-2 kb)", fontsize=10, fontweight="bold", pad=10)
ax1.text(0.02, -1.35, "H3K27ac / H3K4me3 from ENCODE4 human placenta ChIP-seq (GRCh38);\n"
                      "3/10 leads carry an active mark within 2 kb => sparse direct placental promoter/enhancer overlap.",
         fontsize=7.6, color=C["gray"])
ax1.set_ylim(len(names) + 0.4, -2.2)
for s in ax1.spines.values(): s.set_visible(False)

ax2.axis("off")
ax2.set_title("B. Placental Hi-C loop target reassignment (+-25 kb anchor)", fontsize=10, fontweight="bold", pad=10)
rows = [
    ("GLIS3  rs10758593", "GLIS3", "19 kb", "same gene", C["green"]),
    ("KCNJ11 rs4148646", "ABCC8", "0.6 kb", "DIFFERENT", C["orange"]),
    ("MTNR1B rs10466351", "MTNR1B", "98 kb", "same gene", C["green"]),
    ("DGKB   rs10487796", "DGKB", "260 kb", "same gene", C["green"]),
    ("NUDT5  rs10795945", "CAMK1D", "308 kb", "DIFFERENT", C["orange"]),
    ("FOXA2  rs6113722", "(no promoter)", "-", "no annotation", C["gray"]),
]
ax2.text(0.02, 0.95, "Lead locus", fontsize=8.2, fontweight="bold")
ax2.text(0.44, 0.95, "Hi-C partner TSS", fontsize=8.2, fontweight="bold")
ax2.text(0.72, 0.95, "Dist.", fontsize=8.2, fontweight="bold")
ax2.text(0.84, 0.95, "Assignment", fontsize=8.2, fontweight="bold")
yy = 0.87
for a, b, c, tag, col in rows:
    ax2.add_patch(plt.Rectangle((0.01, yy - 0.085), 0.98, 0.11, facecolor=C["light"], edgecolor=col, lw=0.9, transform=ax2.transAxes))
    ax2.text(0.02, yy - 0.03, a, fontsize=7.8, color=C["dark"], transform=ax2.transAxes)
    ax2.text(0.44, yy - 0.03, b, fontsize=7.8, fontweight="bold", color=col, transform=ax2.transAxes)
    ax2.text(0.72, yy - 0.03, c, fontsize=7.6, color=C["dark"], transform=ax2.transAxes)
    ax2.text(0.84, yy - 0.03, tag, fontsize=7.4, fontweight="bold", color=col, transform=ax2.transAxes)
    yy -= 0.135
ax2.text(0.02, 0.05, "KCNJ11 lead loops to ABCC8 (KATP partner, 606 bp to TSS) and NUDT5 lead to CAMK1D:\n"
                      "direct 3D evidence that nearest-gene assignment is not unique. Loops != functional E-P link.",
         fontsize=7.6, color=C["gray"], transform=ax2.transAxes)
ax2.set_xlim(0, 1); ax2.set_ylim(0, 1)
plt.tight_layout()
plt.savefig(f"{OUT}/思路AR_ENCODE胎盘表观与Hi-C靶基因.png", dpi=200, bbox_inches="tight")
plt.close()

# ---------- AS ----------
bw = {r["gene"]: r for r in egg["datasets"]["EGG_maternal_birthweight_2019"]["rows"]}
pw = {r["gene"]: r for r in egg["datasets"]["EGG_maternal_placental_weight_2023"]["rows"]}
genes = [g for g in bw if bw[g]["status"] == "OK" and pw[g]["status"] == "OK"]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.8), gridspec_kw={"width_ratios": [1.25, 1]})
x = np.arange(len(genes)); w = 0.36
bwv = [-math.log10(max(bw[g]["egg_p"], 1e-300)) for g in genes]
pwv = [-math.log10(max(pw[g]["egg_p"], 1e-300)) for g in genes]
ax1.bar(x - w/2, bwv, w, label="Maternal offspring birth weight (2019)", color=C["blue"], alpha=0.9)
ax1.bar(x + w/2, pwv, w, label="Maternal placental weight (2023)", color=C["orange"], alpha=0.9)
ax1.axhline(-math.log10(0.05), color=C["red"], ls="--", lw=1, label="P = 0.05")
ax1.set_xticks(x); ax1.set_xticklabels(genes, rotation=45, ha="right", fontsize=8)
ax1.set_ylabel("-log10(P) in independent EGG maternal GWAS")
ax1.set_title("A. External validity of the 11 GDM leads in maternal-fetal traits", fontsize=10, fontweight="bold", pad=10)
ax1.legend(fontsize=7.4, loc="upper right")
ax1.grid(axis="y", alpha=0.25)

fisher = []
for g in genes:
    p = bw[g]["egg_p"] * pw[g]["egg_p"]
    fisher.append(-2 * (math.log(max(bw[g]["egg_p"], 1e-300)) + math.log(max(pw[g]["egg_p"], 1e-300))))
fisher = [-2 * (math.log(max(bw[g]["egg_p"], 1e-300)) + math.log(max(pw[g]["egg_p"], 1e-300))) for g in genes]
from scipy import stats
fp = [stats.chi2.sf(v, 4) for v in fisher]
xs = [rank[g] for g in genes]; ys = [-math.log10(max(p, 1e-300)) for p in fp]
ax2.scatter(xs, ys, s=55, color=C["blue"], edgecolor="white")
for g, xv, yv in zip(genes, xs, ys):
    ax2.annotate(g, (xv, yv), xytext=(4, 4), textcoords="offset points", fontsize=7.4)
rho, pr = stats.spearmanr(xs, ys)
ax2.set_xlabel("Translational ranking score (illustrative)")
ax2.set_ylabel("-log10(joint Fisher P, BW + PW)")
ax2.set_title(f"B. Ranking score vs independent maternal-fetal evidence\nSpearman rho = {rho:.3f}, P = {pr:.3f}", fontsize=10, fontweight="bold", pad=10)
ax2.grid(alpha=0.25)
ax2.text(0.03, 0.96, "5/10 leads joint P<0.05 (binom P=6.4e-5),\nbut ranking score is NOT associated with\nindependent maternal-fetal evidence.",
         transform=ax2.transAxes, va="top", fontsize=7.8, color=C["red"],
         bbox=dict(boxstyle="round,pad=0.4", fc="#fff7ed", ec=C["red"], lw=0.8))
plt.tight_layout()
plt.savefig(f"{OUT}/思路AS_EGG母胎表型外部效度.png", dpi=200, bbox_inches="tight")
plt.close()
print("figures done")
