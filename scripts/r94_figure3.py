#!/usr/bin/env python3
"""R94 Figure 3: amplitude-dependent exponential amplification of lead-centred coloc inflation
   across the 27-condition exact-null parameter grid (R93)."""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = pd.read_csv("/workspace/GDM_evidence_boundary_repo/results/r93_grid_summary.csv")
p12s = [1e-6, 1e-5, 1e-4]
colors = {1e-6: "#1f77b4", 1e-5: "#e69f00", 1e-4: "#d62728"}
labels = {1e-6: "p12 = 1e-6", 1e-5: "p12 = 1e-5", 1e-4: "p12 = 1e-4"}
zs = sorted(d["Z"].unique())

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.35))

# Panel A: median inflation ratio (geometric mean over rho, min-max error band) + log-linear scaling-law fits
fit_rows = []
xg = np.linspace(3.30, 6.20, 60)
for p12 in p12s:
    xs, ys, lo, hi = [], [], [], []
    for z in zs:
        s = d[(d["Z"] == z) & (d["p12"] == p12)]["med_ratio"].values
        xs.append(z)
        ys.append(np.exp(np.mean(np.log(s))))
        lo.append(np.exp(np.mean(np.log(s))) - s.min())
        hi.append(s.max() - np.exp(np.mean(np.log(s))))
    xs, ys = np.array(xs), np.array(ys)
    b, a = np.polyfit(xs, np.log(ys), 1)
    pred = a + b * xs
    ss_res = ((np.log(ys) - pred) ** 2).sum()
    ss_tot = ((np.log(ys) - np.log(ys).mean()) ** 2).sum()
    r2 = 1 - ss_res / ss_tot
    fit_rows.append((p12, b, np.exp(b), r2))
    ax1.errorbar(xs, ys, yerr=[lo, hi], fmt="o-", color=colors[p12], lw=2.2, ms=6,
                 capsize=3, elinewidth=1.0,
                 label=f"{labels[p12]}  (fit e^(b|z|), b={b:.2f}, R2={r2:.3f})")
    ax1.plot(xg, np.exp(a + b * xg), "--", color=colors[p12], lw=1.1, alpha=0.75)
print("scaling-law fits (p12, slope b, exp(b) per unit |z|, R2):")
for row in fit_rows:
    print("  p12=%.0e  b=%.4f  exp(b)=%.2f  R2=%.5f" % row)
ax1.axvline(4.753, color="#555555", ls="--", lw=1.0, alpha=0.8)
ax1.text(4.79, 2.0, "observed\nNUDT5\nz = 4.753", fontsize=7.5, color="#444444", va="bottom")
ax1.set_yscale("log")
ax1.set_ylim(1, 1e7)
ax1.set_xticks(zs)
ax1.set_xticklabels(["3.50", "4.753", "6.00"])
ax1.set_xlabel("GDM lead amplitude (|z|)")
ax1.set_ylabel("Median PP.H4 inflation, lead-centred / full (log scale)")
ax1.set_title("A. Scaling law: median inflation e^(b|z|), dashed = log-linear fit", fontsize=9.5)
ax1.grid(alpha=0.25, which="both")
ax1.legend(fontsize=6.8, loc="upper left", framealpha=0.92)

# Panel B: false H4>0.8 rate, lead-centred vs full paired region
for p12 in p12s:
    ys = [d[(d["Z"] == z) & (d["p12"] == p12)]["SUB_p08"].mean() * 100 for z in zs]
    ax2.plot(zs, ys, "s-", color=colors[p12], lw=2.2, ms=6, label="lead ±50 kb, " + labels[p12])
    for z, y in zip(zs, ys):
        if y > 0:
            ax2.text(z, y + 1.6, f"{y:.0f}%", ha="center", fontsize=7.8, color=colors[p12])
full_max = [d[d["Z"] == z]["FULL_p08"].max() * 100 for z in zs]
ax2.plot(zs, full_max, "^--", color="#2b8cbe", lw=1.8, ms=6,
         label="full paired region (max over grid, <= 1%)")
ax2.axvline(4.753, color="#555555", ls="--", lw=1.0, alpha=0.8)
ax2.set_ylim(-3, 82)
ax2.set_xticks(zs)
ax2.set_xticklabels(["3.50", "4.753", "6.00"])
ax2.set_xlabel("GDM lead amplitude (|z|)")
ax2.set_ylabel("P(PP.H4 > 0.8) under exact null (%)")
ax2.set_title("B. False H4>0.8 rate (200 reps per condition)", fontsize=10)
ax2.grid(alpha=0.25)
ax2.legend(fontsize=7.5, loc="upper left")

fig.suptitle("Lead-centred subset inflation grows exponentially with signal amplitude (R93, 27-condition exact-null grid)",
             fontsize=10.2, y=1.01)
plt.tight_layout()
plt.savefig("/workspace/Figure3_amplitude_inflation_R94.png", dpi=180, bbox_inches="tight")
plt.close()
print("saved /workspace/Figure3_amplitude_inflation_R94.png")
