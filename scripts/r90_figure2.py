#!/usr/bin/env python3
"""R90 Figure 2: peak-separation localisation of lead-centred coloc inflation (R87 sweep)."""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = pd.read_csv("/workspace/GDM_evidence_boundary_repo/results/r87_separation_sweep.csv")
g = d.groupby("sep_kb").agg(
    full_med=("PP_H4_FULL", "median"),
    full_p=("PP_H4_FULL", lambda s: (s > 0.8).mean()),
    sub_med=("PP_H4_SUB", "median"),
    sub_p=("PP_H4_SUB", lambda s: (s > 0.8).mean()),
).reset_index()

x = g["sep_kb"].values
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))

# Panel A: median PP.H4 (log scale)
ax1.plot(x, g["full_med"].clip(lower=1e-5), "o-", color="#1f77b4", lw=2.2, ms=6,
         label="Full paired region (536 SNPs)")
ax1.plot(x, g["sub_med"].clip(lower=1e-5), "s-", color="#d62728", lw=2.2, ms=6,
         label="GDM lead ±50 kb (subset)")
ax1.axvspan(80, 105, color="#ffcc80", alpha=0.35, zorder=0)
ax1.text(92.5, 0.009, "NUDT5 geometry\n~85-100 kb", ha="center", va="bottom", fontsize=8, color="#8a4b00")
ax1.set_yscale("log")
ax1.set_ylim(1e-5, 1.5)
ax1.set_xlabel("Peak separation (kb)")
ax1.set_ylabel("Median PP.H4 (log scale)")
ax1.set_title("A. Median PP.H4 by window rule", fontsize=10)
ax1.grid(alpha=0.25, which="both")
ax1.legend(fontsize=8, loc="upper right")
ax1.annotate("0 kb: coincident peaks\n(not a false-positive case)", xy=(0, 0.5656),
             xytext=(14, 0.02), fontsize=7.5, color="#444444",
             arrowprops=dict(arrowstyle="->", color="#666666", lw=0.9))

# Panel B: false H4 > 0.8 rate
ax2.plot(x, g["full_p"] * 100, "o-", color="#1f77b4", lw=2.2, ms=6,
         label="Full paired region")
ax2.plot(x, g["sub_p"] * 100, "s-", color="#d62728", lw=2.2, ms=6,
         label="GDM lead ±50 kb (subset)")
ax2.axvspan(80, 105, color="#ffcc80", alpha=0.35, zorder=0)
for xi, yi in zip(x, g["sub_p"] * 100):
    if yi > 0:
        ax2.text(xi, yi + 1.8, f"{yi:.1f}%", ha="center", fontsize=8, color="#b2182b")
ax2.set_ylim(-2, 45)
ax2.set_xlabel("Peak separation (kb)")
ax2.set_ylabel("P(PP.H4 > 0.8) under exact null (%)")
ax2.set_title("B. False H4>0.8 rate (200 reps / distance)", fontsize=10)
ax2.grid(alpha=0.25)
ax2.legend(fontsize=8, loc="upper right")
ax2.annotate("0 kb: coincident peaks\n(not interpreted as FPR)", xy=(0, 37.0),
             xytext=(28, 41), fontsize=7.5, color="#444444",
             arrowprops=dict(arrowstyle="->", color="#666666", lw=0.9))

fig.suptitle("Lead-centred subset inflation is geometrically localised to ~85-100 kb (R87 exact-null simulation)",
             fontsize=10.5, y=1.01)
plt.tight_layout()
plt.savefig("/workspace/Figure2_peak_separation_inflation_R90.png", dpi=180, bbox_inches="tight")
plt.close()
print("saved", "/workspace/Figure2_peak_separation_inflation_R90.png")
print(g.to_string(index=False))
