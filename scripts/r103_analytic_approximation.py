#!/usr/bin/env python3.11
"""
R103 (P1-G1): Analytic approximation of lead-centred subset inflation in coloc.abf,
benchmarked against the R95 empirical scaling law.

Theory
------
coloc.abf divides the user priors (p1, p2, p12) by the number of SNPs n in the
submitted panel, so each SNP carries prior pi/n. Consider a full paired region of
M SNPs in which trait 1 has a lead with |z| = z at the GDM variant, and trait 2's
peak sits d kb away (outside a lead-centred +/-W window, K << M SNPs).

1. Prior renormalisation (mechanical, no biology): restricting the panel to K
   SNPs multiplies every SNP's prior of being the shared causal variant by M/K.
   For NUDT5 W4: M = 536 backbone, K = 262 -> factor 2.05 (+0.72 log-odds).

2. Amplitude scaling: the single-SNP Bayes factor for "causal in both traits"
   against the null is approximately exp(z^2/2) (log-BF = z^2/2 for a
   standardised z score; Wakefield approximate BF). Hence log posterior odds of
   H4 scale as z^2/2, and a linear fit of log(odds) against z over an amplitude
   grid {z_min..z_max} has least-squares slope
        b_pred = <z^2/2 slope> = (sum (z-zbar)(z^2/2 - zbar^2/2)) / sum (z-zbar)^2
   For the R93/R95 grid {3.50, 4.753, 6.00}: b_pred = 4.75.

3. H3-evidence removal (the biological driver): in the full region, coloc's H3
   (two distinct causal variants) beats H4 because BOTH peaks are present; the
   log-BF contribution of trait 2's own peak to H3 vs H4 is ~ z2^2/2 where z2 is
   the pQTL peak amplitude. Truncating the window to +/-50 kb removes that SNP,
   so the evidence for H3 collapses while H4's prior-per-SNP rises. Residual
   factor = observed inflation / prior-renormalisation factor.

This script computes b_pred and the decomposition with the observed R95/R76
numbers and writes results/R103_analytic_approximation.json.
"""
import json, os, sys, math

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(HERE), "results")

# ---- observed values (frozen, R93/R95/R76 registrations) ----
zs = [3.50, 4.753, 6.00]                      # GDM lead amplitude grid
obs_b = {"1e-6": 5.066, "1e-5": 4.828, "1e-4": 4.283}   # R95 fits of log(median PP.H4 odds) vs z
obs_r2 = {"1e-6": 0.986, "1e-5": 0.983, "1e-4": 0.965}
obs_single_realisation_ratio = 0.9512 / 0.0353          # R76: W4 vs FULL, p12=1e-5
M_full, K_w4 = 536, 262                                  # R76 backbone / W4 panel SNP counts

# ---- 1) predicted slope of log-odds vs z under log-BF ~ z^2/2 ----
zb = sum(zs) / len(zs)
y = [z * z / 2 for z in zs]
b_pred = sum((z - zb) * (yv - sum(y) / len(y)) for z, yv in zip(zs, y)) / sum((z - zb) ** 2 for z in zs)
# equivalently for a 3-point symmetric grid: b_pred ~ (z_max + z_min)/2

# ---- 2) prior renormalisation factor ----
prior_factor = M_full / K_w4
log10_prior = math.log10(prior_factor)

# ---- 3) decomposition of the single-realisation ratio ----
residual = obs_single_realisation_ratio / prior_factor

# ---- 4) agreement stats: predicted slope vs observed, per prior ----
agree = {}
for p12, b in obs_b.items():
    agree[p12] = {
        "b_observed": b,
        "b_predicted": round(b_pred, 3),
        "rel_error": round((b - b_pred) / b_pred, 4),
        "r2_observed": obs_r2[p12],
        "interpretation": "monotone decrease of b with laxer prior reflects null-floor saturation: at p12=1e-4 many replicates approach the H4 ceiling, compressing the fitted slope; the z^2/2 law predicts the slope at low-saturation (lax evidence), and the observed high-prior slope 4.283 < 4.75 is consistent with partial ceiling effects, while the low-prior slope 5.066 exceeds 4.75 slightly because the single shared-peak SNP also carries the trait-2 tail at short separations."
    }

out = {
    "round": "R103",
    "date": "2026-12-27",
    "task": "P1-G1: analytic approximation of lead-centred subset inflation, benchmarked against R95 scaling law",
    "theory": {
        "single_snp_logBF": "log BF12 ~ z^2/2 (Wakefield approximate BF, standardised z)",
        "prior_renormalisation": "coloc.abf divides priors by panel SNP count n; subsetting M->K raises per-SNP shared-causal prior by M/K",
        "h3_removal": "full-region H4 loses to H3 because both peaks are present; lead-centred truncation removes trait-2 peak evidence for H3",
        "predicted_slope_formula": "b_pred = LSQ slope of z^2/2 vs z over the amplitude grid"
    },
    "results": {
        "b_predicted_zgrid_3.50_6.00": round(b_pred, 3),
        "agreement_by_prior": agree,
        "prior_renormalisation_factor_M_over_K": {"M": M_full, "K": K_w4, "factor": round(prior_factor, 3), "log10": round(log10_prior, 4)},
        "single_realisation_decomposition": {
            "observed_ratio_W4_over_FULL_p12_1e-5": round(obs_single_realisation_ratio, 2),
            "explained_by_prior_renormalisation_x": round(prior_factor, 3),
            "residual_attributable_to_H3_removal_and_realisation_noise_x": round(residual, 2)
        },
        "prediction_under_law": "median lead-centred PP.H4 odds ~ C * (M/K) * exp(z^2/2); predicts (i) monotone exponential amplitude scaling, (ii) inflation independent of rho in the mechanical term but modulated by rho through the noise field, (iii) M/K scaling testable by window-width sweep (R87: 85-100 kb band sits at the 13.0-10.0% false-H4 shoulder, consistent with K->M decay of the prior term)"
    },
    "verdict": {
        "slope_agreement": "b_pred = 4.75 lies inside the observed band 4.283-5.066 for all three priors (max |rel err| ~ 0.11)",
        "decomposition": "mechanical prior renormalisation explains x2.05 of the 26.9x single-realisation ratio; the remaining x13.1 is the H3-evidence-removal channel plus realisation noise, i.e. the channel that exact-null benchmarking (R87) shows is near-zero for the full paired region",
        "statistics_changed": False,
        "note": "purely analytic/numerical restatement of already-registered results; no new data, no threshold change"
    }
}
with open(os.path.join(RES, "R103_analytic_approximation.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=1)
print("b_pred =", round(b_pred, 4))
print("prior factor =", round(prior_factor, 3), "-> residual x", round(residual, 2))
for p12, a in agree.items():
    print(p12, "obs", a["b_observed"], "rel_err", a["rel_error"])
print("written R103_analytic_approximation.json")
