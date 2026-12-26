#!/usr/bin/env python3
"""R95: Two-step evidence-routing decision diagram for the methods paper Section 4.6."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, FancyArrowPatch

fig, ax = plt.subplots(figsize=(12.0, 6.6))
ax.set_xlim(0, 12)
ax.set_ylim(0, 6.6)
ax.axis("off")

BLUE = "#1f77b4"; BLUE_BG = "#e8f2fb"
AMBER = "#d98c00"; AMBER_BG = "#fff3dc"
GREEN = "#2a8c55"; GREEN_BG = "#e7f5ec"
RED = "#c0392b"; RED_BG = "#fdecea"
GRAY = "#4a4a4a"

def box(x, y, w, h, text, fc, ec, fontsize=9.0, bold_title=None):
    p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.06,rounding_size=0.08",
                       facecolor=fc, edgecolor=ec, linewidth=1.6)
    ax.add_patch(p)
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fontsize,
            color="#1c1c1c", linespacing=1.35)
    return p

def diamond(cx, cy, w, h, text, fc, ec, fontsize=9.0):
    pts = [(cx, cy + h/2), (cx + w/2, cy), (cx, cy - h/2), (cx - w/2, cy)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=fc, edgecolor=ec, linewidth=1.7))
    ax.text(cx, cy, text, ha="center", va="center", fontsize=fontsize,
            color="#1c1c1c", linespacing=1.3)
    return pts

def arrow(x1, y1, x2, y2, label=None, color=GRAY, lx=None, ly=None, rad=0.0):
    a = FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=13,
                        linewidth=1.5, color=color,
                        connectionstyle=f"arc3,rad={rad}")
    ax.add_patch(a)
    if label:
        ax.text(lx if lx is not None else (x1+x2)/2,
                ly if ly is not None else (y1+y2)/2,
                label, ha="center", va="center", fontsize=8.5,
                fontweight="bold", color=color,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.9))

ax.text(6.0, 6.38, "Two-step evidence-routing decision: cohort overlap → fingerprint vs replication (R95)",
        ha="center", va="center", fontsize=11.5, fontweight="bold", color="#16324f")

# Step 1 gate (top centre)
diamond(6.0, 5.25, 4.4, 1.15,
        "STEP 1  Do the two summary datasets\nshare an underlying cohort / framework?",
        "#eef4fa", BLUE, fontsize=9.2)

# Left branch: same cohort -> fingerprint
box(0.35, 3.55, 3.5, 0.85,
    "SAME-COHORT INTERNAL CONSISTENCY\n(Liu 2026 NIPT framework ↔ Gu 2025 discovery)",
    AMBER_BG, AMBER, fontsize=8.4)
arrow(3.80, 5.05, 2.10, 4.42, label="YES", color=AMBER, lx=2.70, ly=4.88)

box(0.35, 2.15, 3.5, 1.05,
    "Pre-registered lead × phenotype fingerprint\n11 leads × 5 traits = 55 allele-aligned pairs\nFPG 9/11 · HbA1c 11/11 · GDM 11/11 vs BW 7/11 · pBMI 4/11",
    AMBER_BG, AMBER, fontsize=8.0)
arrow(2.10, 3.55, 2.10, 3.22, color=AMBER)

box(0.35, 0.45, 3.5, 1.35,
    "PERMITTED: data harmonisation + pathway directionality\nFORBIDDEN: independent-replication or causal weight\nFORBIDDEN: 11 × 110 Bonferroni over same-cohort traits\n→ does NOT raise the evidence grade",
    "#fff8ec", AMBER, fontsize=8.0)
arrow(2.10, 2.15, 2.10, 1.82, color=AMBER)

# Right branch: independent framework -> Step 2 gate
diamond(8.65, 4.35, 4.4, 1.20,
        "STEP 2  Full paired region + dual-trait\nsignal-presence + symmetric selection\n+ p12 prior sensitivity satisfied?",
        "#eef4fa", BLUE, fontsize=8.6)
arrow(8.20, 5.05, 8.65, 4.97, label="NO", color=BLUE, lx=8.35, ly=5.32)

# Step 2 NO -> inadmissible artifact
box(6.55, 1.75, 5.10, 1.30,
    "INADMISSIBLE ARTIFACT — exclude from evidence grading\nW4 GDM-lead ±50 kb: PP.H4 0.035 → 0.951 (27×; p12=1e-6 still 0.661)\nGLIS3 CS-intersection: PP.H4=0.9996 with min GWAS P=0.013\nLD-aware claims require susie_rss, not a relabelled SNP panel",
    RED_BG, RED, fontsize=8.0)
arrow(8.40, 3.72, 8.20, 3.07, label="NO", color=RED, lx=7.72, ly=3.45)

# Step 2 YES -> independent replication (route around the red box along the right margin)
box(6.55, 0.25, 5.10, 1.20,
    "INDEPENDENT CROSS-FRAMEWORK REPLICATION\nGenDiP 2026 EAS GDM 8/8 same-direction · EUR 10/10\n→ may raise molecular-layer grade (A/B) and test pre-registered predictions",
    GREEN_BG, GREEN, fontsize=8.2)
arrow(10.85, 4.35, 11.35, 1.47, label="YES", color=GREEN, lx=11.72, ly=2.72, rad=-0.22)

plt.tight_layout()
plt.savefig("/workspace/证据分流决策图_SameCohortVsReplication_R95.png", dpi=180, bbox_inches="tight")
plt.close()
print("saved /workspace/证据分流决策图_SameCohortVsReplication_R95.png")
