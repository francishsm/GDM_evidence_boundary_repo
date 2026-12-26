---
registry: GDM_evidence_boundary_predictions
version: 1.2
frozen_at: 2026-12-26
governance: thresholds_frozen_no_post_hoc_relaxation
predictions:
  - id: P1
    name: source_dependence_of_transcript_layer_coloc_flip
    status: OPEN
    refutation_threshold: "PP.H4 >=0.8 or <0.1 stable across >=3 genuinely independent GDM GWAS x cis-eQTL pairs"
    expected_window: "2026-2028"
  - id: P2
    name: GDM_specific_effect_vs_shared_architecture
    status: OPEN
    refutation_threshold: "GDM-specific component >20% of total effect in larger independent East Asian GDM GWAS"
    expected_window: "2027-2029"
  - id: P3
    name: NUDT5_transcript_positive_protein_negative_layer_stratification
    status: OPEN
    refutation_threshold: "one shared causal variant at RNA and protein layers at the GDM lead (PP.H4 >0.8) in paired full-region tests with documented signal-presence check on both traits; lead-centred subsets inadmissible"
    expected_window: "2026-2029"
---

# Predictions Registry — GDM Evidence-Boundary Programme

**Status format:** `OPEN` (awaiting test data) · `SUPPORTED` (pre-registered criterion met) · `REFUTED` (pre-registered criterion met in the opposite direction) · `DEFERRED` (data not yet accessible)
**Governance:** Criteria, thresholds and data triggers are frozen at registration (R80/R84, 2026-12-26). Later results are appended to the log below; criteria are **never** relaxed post hoc. Refutation of any prediction updates the evidence-grading matrix in the methods paper (§4.6) and requires a dated amendment to the main manuscript's Discussion 4.1.

---

## Prediction 1 — Source-dependence of the transcript-layer coloc flip

| Field | Entry |
|---|---|
| **Statement** | In a fourth independent GDM GWAS of comparable or larger size, the GLIS3 and NUDT5 loci should reproduce the cross-source coloc flip (low/ambiguous PP.H4 in the discovery GDM set vs high PP.H4 with an independent cis-eQTL resource), whereas CDKAL1 should remain H3-dominant rather than H4-dominant. |
| **Support criterion** | Directional reproduction of the GLIS3/NUDT5 flip and CDKAL1 H3-dominance in the new dataset under the same fixed-prior full-region coloc protocol. |
| **Refutation criterion** | PP.H4 for the same locus stays stably high (>=0.8) or stably low (<0.1) across >=3 genuinely independent GDM GWAS × cis-eQTL source pairs, i.e. the flip is source-specific rather than a reproducible property of the locus; would refute the source-dependence claim and promote/demote the corresponding molecular-layer grade accordingly. |
| **Test data / trigger** | Next public GDM GWAS with genome-wide summary statistics not sharing cases with Gu 2025 discovery or FinnGen R13 (19,420 cases); eQTLGen whole-blood cis-eQTL held fixed as the transcript-layer anchor. |
| **Registered anchors** | 30 distinct GWAS PMIDs screened (2/30 GDM-specific); FinnGen R13 19,420 cases; external coloc NUDT5 0.931, MYO5C 0.900, KCNJ11 0.032 of 5; deCODE + ARIC same-SNP pQTL agreement. |
| **Expected window** | 2026–2028 (contingent on public release; no preprint assumed). |
| **Status** | `OPEN` |

---

## Prediction 2 — GDM-specific effect vs shared cardiometabolic architecture

| Field | Entry |
|---|---|
| **Statement** | In a larger Chinese/East Asian GDM GWAS, the GDM-specific effect at the shared glycaemic loci (after accounting for the shared maternal cardiometabolic architecture) remains <10% of the total effect, consistent with single-SNP Wald-ratio and hypothesis-generating mediation estimates. |
| **Support criterion** | GDM-specific component <10% of total effect at the lead loci, with no strong GDM-only instrument emerging. |
| **Refutation criterion** | GDM-specific component >20% of total effect in the larger independent cohort, i.e. a materially GDM-specific causal path exists and shared-architecture dominance is falsified. |
| **Test data / trigger** | Larger East Asian GDM GWAS with ancestry-matched BMI / fasting glucose / HbA1c summary statistics; must not share cohort with the discovery dataset. |
| **Registered anchors** | S3.28 single-SNP Wald-ratio (hypothesis-generating); S3.34 MVMR declined (shared cohort, overlapping instruments violate IV independence); post-submission exploratory MVMR-BMI beta=+0.0696, SE=0.0083, P=3.07e-5, BMI conditional F=3.04 (weak instrument, descriptive only); Chinese birth-weight attenuation P=0.434; FPG 9/11 rho=+0.809, HbA1c 11/11 rho=+0.900, BMI rho=-0.082. |
| **Expected window** | 2027–2029 (contingent on GenDiP / Chinese consortium release). |
| **Status** | `OPEN` |

---

## Prediction 3 — Molecular-layer stratification at NUDT5 (transcript positive, protein negative)

| Field | Entry |
|---|---|
| **Statement** | NUDT5 colocalizes with whole-blood cis-eQTL (PP.H4=0.931) but not with the deCODE full-region cis-pQTL (PP.H4=0.035, H3-dominant, causal peaks ~85–100 kb apart). A larger ancestry-matched **full-region** cis-pQTL study should still fail to colocalize with the GDM signal while retaining transcript-layer colocalization. |
| **Support criterion** | Full paired-region pQTL × GDM coloc remains H2/H3-dominant (PP.H4 <=0.2) with a documented signal-presence check, while eQTL × GDM coloc remains PP.H4 >=0.8. |
| **Refutation criterion** | **One shared causal variant at both RNA and protein layers at the GDM lead** (PP.H4 >0.8) in **paired full-region tests with a documented signal-presence check on both traits**, explicitly **NOT** a lead-centred / credible-set subset restriction. Meeting this criterion refutes the transcript-layer-only boundary and promotes the protein layer in the evidence-grading matrix (§4.6). |
| **Anti-artifact rule (R76)** | Any test whose SNP panel is restricted around one trait's lead (e.g. GDM-lead +/-50 kb) is inadmissible for refutation: under identical data and priors that rule inflates NUDT5 PP.H4 from 0.035 to 0.951 (27-fold; 0.661 at p12=1e-6), whereas pQTL-side restrictions give only 0.058–0.071 with H2 dominant. |
| **Geometry advisory (R87/R90, advisory only — threshold unchanged)** | Exact-null simulations show lead-centred inflation is **localised to ~85–100 kb peak separation** (the NUDT5 geometry; false H4>0.8 rate 13.0% at 85 kb and 10.0% at 100 kb under p12=1e-5, Figure 2), and is zero at 25–50 kb and 150–180 kb while full paired-region H4>0.8 is 0/1,500. Reviewers testing Prediction 3 should therefore pay extra attention to high H4 values arising in this 85–100 kb band: they must be backed by paired full-region panels plus documented two-trait signal presence, not lead-centred truncation. This advisory adds **no** new criterion and does **not** modify the >0.8 full-region refutation threshold. |
| **Power caveat (quantified in R88)** | deCODE N=35,378 detects the sentinel pQTL at P~7e-19 (effect 0.0667–0.0676 SD for MAF 0.42–0.58); at 80% power the minimum detectable per-allele effect is 0.0473–0.0479 SD at α=5e-8 (70.9% of sentinel), 0.0395–0.0401 SD at α=1e-5 (59.3%) and 0.0211–0.0213 SD at α=0.05 (31.6%). At a GDM-lead-equivalent effect (0.0357–0.0362 SD), power is 24.3% at 5e-8, 63.2% at 1e-5 and 99.7% at 0.05. Thus the negative result reflects peak separation rather than genome-wide power failure, while a residual protein effect below ~0.047 SD cannot be excluded — hence the explicit >0.8 full-region refutation threshold. |
| **Test data / trigger** | Next public full-region cis-pQTL summary dataset (deCODE update, UKB-PPP release, or ProteoNexus reprocessing) covering NUDT5 with both-trait signal presence documented. |
| **Registered anchors** | eQTLGen transcript layer 0.931 vs deCODE full-region pQTL 0.035 (H3=0.504, N=35,378, 536 aligned variants after 544 alignment / 537 dedup / 26 palindrome exclusion, sentinel P~7e-19, peaks ~85–100 kb apart); R76 W4 27-fold inflation; R64c GLIS3 CS-intersection H4=0.9996 with region min GWAS P=0.013 rejected as artifact. |
| **Expected window** | 2026–2029 (contingent on full-summary pQTL access; Synapse-gated UKB-PPP remains deferred). |
| **Status** | `OPEN` |

---

## Frozen negative controls and inadmissible tests

| Control | Registered number | Rule |
|---|---|---|
| R76 W0/W1 paired-region subset control | 536 SNPs, H2=0.4611, H3=0.5036, H4=0.0353 | W0 and W1 are **identical** because rsID joining onto the 1,171 discovery variants bounds positions to chr10:12,160,867–12,360,467; this is a paired-region subset-selection control, **not** a genuine 2-Mb two-sided full-region contrast. |
| R76 W4 GDM-lead +/-50 kb | 262 SNPs, H4=0.9512; p12=1e-6 -> 0.6608, p12=1e-4 -> 0.9949 | Inadmissible for Prediction 3 refutation; admissible only as a positive control of selection bias. |
| R64c GLIS3 CS-intersection | H4=0.9996, region min GWAS P=0.013 | Rejected as artifact: no real GWAS signal in the region; credible-set intersection without signal presence manufactures H4. |
| coloc.abf P-value mode | p1=p2=1e-4, p12=1e-5; N_gwas=79,869, s=12,024/79,869, N_pqtl=35,378 | Does **not** use LD at all; ancestry-matched LD claims require `susie_rss`, not P-value-mode ABF. |

---

## Update log

| Date | Round | Action |
|---|---|---|
| 2026-12-26 | R80 | Three falsifiable predictions frozen in main manuscript Discussion 4.1. |
| 2026-12-26 | R84 | Predictions anchored to the three most likely reviewer objections in the response template. |
| 2026-12-26 | R86 | Registry created; all three predictions `OPEN`; no post-hoc threshold changes. |
| 2026-12-26 | R87 | Exact-null simulation benchmark added to Methods Note (500 reps, p12 sensitivity; separation sweep 0–180 kb): lead-centred inflation localised to 85–100 kb; no prediction threshold changed. |
| 2026-12-26 | R88 | Quantitative single-SNP detectability bound added to Prediction 3 power caveat (80% power: 0.0473–0.0479 SD at 5e-8 = 70.9% of sentinel); no prediction threshold changed. |
| 2026-12-26 | R89 | Machine-readable YAML front-matter added (P1/P2/P3 id, status, frozen threshold, expected window); status remains `OPEN` for all three. |
| 2026-12-26 | R90 | Figure 2 (peak-separation localisation) and quantitative protein-layer power bound synced into main Limitations/Conclusions, supplement R71/R76 and R85 Methods Note; no prediction threshold changed. |
| 2026-12-26 | R91 | Non-binding geometry advisory added to Prediction 3 (85–100 kb inflation band from R87/R90 Figure 2); explicit statement that no criterion is added and the >0.8 full-region refutation threshold is unchanged; status remains `OPEN`. |
| 2026-12-26 | R93 | Strengthening batch landed: LD-aware SuSiE-coloc cross-check (no corroboration of P-value-mode high H4), Liu 2026 five-phenotype minimal fingerprint (same-cohort only), 27-condition exact-null parameter-grid generalisation (FULL P(H4>0.8)<=0.010); all three predictions remain `OPEN`, no threshold changed. |

---

**Associated deposits:** Zenodo concept DOI `10.5281/zenodo.25612117` (resolving to the latest version; the v8 deposit `10.5281/zenodo.25651259` anchors this registry v1.2 and the R79–R93 audit trail); GitHub `francishsm/GDM_evidence_boundary_repo`. Project registries: `results/R76_same_source_subset_inflation.json`, `results/R80_discussion_layered_prediction.json`, `results/R84_reviewer_response_template.json`, `results/R93_strengthening_and_repair.json`.
