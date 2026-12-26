#!/usr/bin/env python3
"""R88: quantitative detectability / power boundary for the NUDT5 deCODE protein layer."""
import json
import numpy as np
from scipy.stats import norm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

N = 35378
MAFS = {"f=0.42": 0.42, "f=0.50": 0.50, "f=0.58": 0.58}
ALPHAS = {"genome-wide 5e-8": 5e-8, "locus 1e-5": 1e-5, "nominal 0.05": 0.05}
Z80 = norm.ppf(0.90)  # z_{0.80} = 0.8416 (one-sided for |Z| under large-signal approx)

def se_beta(N, f):
    return 1.0 / np.sqrt(N * 2 * f * (1 - f))

def power(beta, se, alpha):
    c = norm.ppf(1 - alpha / 2)
    return norm.sf(c - beta / se) + norm.sf(c + beta / se)

def beta_min(se, alpha, pwr=0.80):
    c = norm.ppf(1 - alpha / 2)
    zp = norm.ppf(pwr)
    return (c + zp) * se

z_sentinel = norm.isf(7e-19 / 2)   # |z| at P ~ 7e-19
z_gdm = norm.isf(2e-6 / 2)         # |z| at GDM lead P ~ 2e-6

out = {"N": N, "z_sentinel_at_7e-19": float(z_sentinel),
       "z_gdm_lead_at_2e-6": float(z_gdm), "by_maf": {}}
for lbl, f in MAFS.items():
    se = se_beta(N, f)
    b_sent = z_sentinel * se
    b_gdm = z_gdm * se
    out["by_maf"][lbl] = {
        "MAF": f, "SE_beta_SD": float(se),
        "beta_sentinel_SD": float(b_sent), "beta_gdm_lead_SD": float(b_gdm),
        "min_detectable_effect_80pct": {a: float(beta_min(se, al)) for a, al in ALPHAS.items()},
        "min_detectable_as_fraction_of_sentinel": {a: float(beta_min(se, al) / b_sent) for a, al in ALPHAS.items()},
        "power_at_gdm_lead_effect": {a: float(power(b_gdm, se, al)) for a, al in ALPHAS.items()},
    }

# Plot (f=0.50 main analysis)
f = 0.50
se = se_beta(N, f)
b_sent = z_sentinel * se
b_gdm = z_gdm * se
betas = np.linspace(0, 0.085, 400)
plt.figure(figsize=(7.2, 4.4))
colors = ["#1f77b4", "#ff7f0e", "#2ca02c"]
for (lbl, al), col in zip(ALPHAS.items(), colors):
    plt.plot(betas, [power(b, se, al) for b in betas], label=f"alpha = {lbl}", color=col, lw=2)
    bm = beta_min(se, al)
    plt.axvline(bm, color=col, ls=":", lw=1.2)
    plt.text(bm + 0.0008, 0.12 + 0.08 * list(ALPHAS.keys()).index(lbl),
             f"80%: {bm:.4f} SD\n({bm/b_sent*100:.0f}% of sentinel)", color=col, fontsize=8)
plt.axvline(b_sent, color="black", lw=1.4, ls="--")
plt.text(b_sent + 0.0008, 0.90, "sentinel pQTL\nP~7e-19\n(0.0665 SD)", fontsize=8)
plt.axvline(b_gdm, color="gray", lw=1.2, ls="-.")
plt.text(b_gdm + 0.0008, 0.72, "GDM-lead effect\nP~2e-6\n(0.0354 SD)", fontsize=8, color="#444444")
plt.axhline(0.80, color="#999999", lw=0.9, ls="--")
plt.xlabel("Per-allele protein effect beta (SD units, standardized quantitative trait)")
plt.ylabel("Power to detect at a single lead SNP")
plt.title("NUDT5 deCODE pQTL (N=35,378, MAF=0.50): minimum detectable effect")
plt.ylim(0, 1.02)
plt.legend(loc="lower right", fontsize=8)
plt.tight_layout()
plt.savefig("/workspace/NUDT5_蛋白层效能曲线_R88.png", dpi=170)
plt.close()

with open("/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r88_power.json", "w") as fp:
    json.dump(out, fp, indent=2)

print(json.dumps(out, indent=2))
