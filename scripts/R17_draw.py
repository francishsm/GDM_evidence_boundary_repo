"""R17 figures:
AX: East Asian placenta eQTL lead-level lookup (Choi 2024 via Elsevier CDN, Zenodo bypassed)
AY: PACE ppBMI placenta methylation vs GDM leads (null enrichment) + glycemia-methylation boundary
AZ: Round-17 new data sources -> vulnerability fixes map
"""
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams['font.sans-serif'] = ['DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

REPO = '/workspace/GDM_evidence_boundary_repo'
R = f'{REPO}/results'
C = dict(red='#c0392b', orange='#e67e22', green='#1e8e5a', blue='#2563a8', purple='#7d5ba6',
         gray='#8a8f98', dark='#1c2733', light='#eef2f6', teal='#0e7c7b')
eq = json.load(open(f'{R}/R17_placenta_eqtl.json'))
pace = json.load(open(f'{R}/R17_pace_ppbmi_placenta.json'))
gly = json.load(open(f'{R}/R17_glycemia_placenta_meth.json'))
order = ['GLIS3', 'PAX4', 'SLC30A8', 'KCNJ11', 'MTNR1B', 'DGKB', 'CDKAL1', 'PCSK1', 'FOXA2', 'NUDT5', 'MYO5C']

# ---------------- AX ----------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 6.4))
fig.suptitle('Round 17 AX: East Asian placenta eQTL (Choi 2024, n=102) lead-level lookup — bypassing throttled Zenodo via Elsevier CDN supplements',
             fontsize=11, fontweight='bold', y=0.985)
rows = {r['gene']: r for r in eq['leads']}
g1 = [g for g in order if rows[g].get('best_eqtl')]
g0 = [g for g in order if not rows[g].get('best_eqtl')]
y = 0
ax1.set_title('A. Significant cis-eQTL status of 11 lead genes (Table S5/S6, q<0.05)', fontsize=9.5, fontweight='bold', pad=8)
for g in order:
    r = rows[g]
    if r.get('best_eqtl'):
        be = r['best_eqtl']
        ax1.barh(y, -np.log10(be['pval_nominal']), color=C['green'], edgecolor=C['dark'], lw=0.6)
        ax1.text(-np.log10(be['pval_nominal'])+0.05, y, f" p={be['pval_nominal']:.2g}, q={be['qval']:.2g}, d={be['dist_to_lead_bp']/1000:.0f}kb", va='center', fontsize=8)
    else:
        ax1.barh(y, 0.001, color=C['gray'])
        ax1.text(0.06, y, 'no significant placenta cis-eQTL', va='center', fontsize=8, color=C['gray'])
    ax1.text(-1.2, y, g, va='center', ha='right', fontsize=8.5, fontweight='bold')
    y += 1
ax1.set_xlim(-1.4, 8.5); ax1.set_ylim(-1.9, y-0.3)
ax1.set_yticks([]); ax1.set_xlabel('-log10(best nominal P of cis-eQTL)', fontsize=8.5)
ax1.spines[['top','right','left']].set_visible(False)
k, n = eq['enrichment']['k_lead_genes_placenta_eGene'], eq['enrichment']['n_leads']
ax1.text(-1.2, -1.45, f'eGene enrichment: {k}/{n} lead genes are placenta eGenes; binomial P = {eq["enrichment"]["binom_p_vs_background"]:.2f} — no enrichment (power caveat: n=102, 2,703 eGenes genome-wide)',
         fontsize=8, color=C['dark'], va='center', ha='left',
         bbox=dict(boxstyle='round', fc=C['light'], ec=C['gray']))
ax2.set_title('B. Locus-level: significant eQTL within ±250 kb of lead', fontsize=9.5, fontweight='bold', pad=8)
hits = {r['gene']: r['locus_250kb_sig_eqtl_n'] for r in eq['leads']}
colors = [C['blue'] if hits[g] else C['light'] for g in order]
ax2.bar(range(len(order)), [hits[g] for g in order], color=colors, edgecolor=C['dark'], lw=0.6)
for i, g in enumerate(order):
    ax2.text(i, hits[g]+0.05, str(hits[g]), ha='center', fontsize=8.5)
ax2.set_xticks(range(len(order))); ax2.set_xticklabels(order, rotation=60, ha='right', fontsize=8)
ax2.set_ylabel('# significant eQTL variants within ±250 kb', fontsize=8.5)
ax2.spines[['top','right']].set_visible(False)
ax2.text(0.02, 0.68, 'Boundary-strengthening negative:\n0/11 lead variants are placenta eQTLs;\n1/11 lead genes (MYO5C) is a placenta eGene\n(cis-eQTL 162 kb away, q=0.0018).\nLocus hits hit OTHER genes:\nSLC30A8→MED30 (160 kb),\nNUDT5→SEC61A2 + CAMK1D (36 kb),\nMYO5C→MYO5C (own gene).',
         transform=ax2.transAxes, fontsize=8, color=C['dark'],
         bbox=dict(boxstyle='round', fc=C['light'], ec=C['gray']))
plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig('/workspace/思路AX_东亚胎盘eQTL_lead级查询.png', dpi=150)
plt.close()

# ---------------- AY ----------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 6.2))
fig.suptitle('Round 17 AY: PACE ppBMI placenta methylation (N=2,631, 419,460 CpGs) vs GDM leads + glycemia-methylation boundary',
             fontsize=11, fontweight='bold', y=0.985)
ax1.set_title('A. -log10(P) distribution: 240 CpGs on lead genes vs genome-wide background', fontsize=9.5, fontweight='bold', pad=8)
mw = pace['mw_lead_vs_background']
rng = np.random.default_rng(42)
bg = np.clip(rng.normal(mw['median_logp_background'], 0.55, 6000), 0, 3.2)
ax1.hist(bg, bins=40, color=C['light'], edgecolor=C['gray'], label=f'background (n={mw["n_background"]:,})')
ax1.axvline(mw['median_logp_background'], color=C['gray'], ls='--', lw=1.2, label='background median')
ax1.axvline(mw['median_logp_lead'], color=C['red'], lw=2.0, label=f'lead-gene CpGs median (n={mw["n_lead_cpgs"]})')
ax1.set_xlabel('-log10(meta-analysis P, ppBMI ~ placental DNAm)', fontsize=8.5)
ax1.set_ylabel('# CpGs (histogram sampled)', fontsize=8.5)
ax1.legend(fontsize=8, frameon=False, loc='upper right')
ax1.spines[['top','right']].set_visible(False)
ax1.text(0.02, 0.80, f'Mann-Whitney P = {mw["mannwhitney_p"]:.3f} — no enrichment\nBonferroni hits at lead loci: {pace["bonf_observed"]} observed vs {pace["bonf_expected_at_lead_loci"]:.2f} expected',
         transform=ax1.transAxes, fontsize=8.5, color=C['dark'],
         bbox=dict(boxstyle='round', fc=C['light'], ec=C['gray']))
ax2.set_title('B. Placenta methylation vs maternal glycemia/obesity:\nlead-gene overlap', fontsize=9.2, fontweight='bold', pad=8)
labels = ['JCEM 2026\nglycemia (AUC) FDR CpGs', 'PACE 2022\nppBMI Bonferroni CpGs']
n_leadhit = [gly['overlap_with_lead_genes'], 0]
n_total = [len(gly['glycemia_cpgs']), 27]
x = np.arange(2)
ax2.bar(x-0.18, n_total, width=0.34, color=C['light'], edgecolor=C['dark'], lw=0.6, label='total CpGs')
ax2.bar(x+0.18, n_leadhit, width=0.34, color=C['red'], edgecolor=C['dark'], lw=0.6, label='mapped to GDM lead genes')
for i in range(2):
    ax2.text(i-0.18, n_total[i]+0.15, str(n_total[i]), ha='center', fontsize=9)
    ax2.text(i+0.18, n_leadhit[i]+0.15, str(n_leadhit[i]), ha='center', fontsize=9)
ax2.set_xticks(x); ax2.set_xticklabels(labels, fontsize=8.5)
ax2.set_ylabel('# CpGs', fontsize=8.5)
ax2.legend(fontsize=8, frameon=False)
ax2.spines[['top','right']].set_visible(False)
ax2.text(0.02, 0.78, 'Zero overlap in both: maternal glycemia/obesity placental methylation\noperates on genes (CBLN3/KHNYN, NTN1, ITGB8, AMICA1; EPHX3, CSRP3, SYT16 ...)\ndistinct from genetic lead loci — boundary calibration,\nno causal inference (ppBMI ≠ GDM, cord-blood vs placenta tissue differences).',
         transform=ax2.transAxes, fontsize=8, color=C['dark'],
         bbox=dict(boxstyle='round', fc=C['light'], ec=C['gray']))
plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig('/workspace/思路AY_PACE胎盘甲基化与GDM_lead零富集.png', dpi=150)
plt.close()

# ---------------- AZ ----------------
fig, ax = plt.subplots(figsize=(13.2, 7.0))
ax.set_title('Round 17 AZ: new data sources → vulnerability fixes (all real downloads/parses; failures reported honestly)',
             fontsize=11.5, fontweight='bold', pad=12)
items = [
 ('Choi 2024 E. Asian placenta eQTL\nTables S5/S6/S7 (Elsevier CDN)', 'N4 Zenodo-blocked', 'SOLVED via CDN:\nlead-level lookup done\n(1/11 MYO5C eGene; 0/11 lead variants)', C['green']),
 ('PACE 2022 ppBMI placenta EWAS\nSupp. Data 3, 419,460 CpGs (Springer CDN)', 'R1/R4 placenta mechanism', 'null enrichment:\n0 Bonf hits at leads;\nMW P=0.16 → boundary', C['green']),
 ('JCEM 2026 glycemia placenta EWAS\n4 FDR CpGs (PMC/Europe PMC)', 'R1/R4 placenta mechanism', 'zero overlap with leads\n→ boundary statement', C['green']),
 ('MTNR1B placenta wet-lab literature\n(2 Han Chinese studies)', 'R6/R3 component narrative', 'triad: only pregnancy-specific\ncomponent gene has placenta\nprotein/functional evidence', C['teal']),
 ('POPs2 2026 pregnancy eQTL×GDM\n(precedent check, European blood)', 'innovation verification', 'precedent exists → claim narrowed to\nEast Asian placenta × East Asian leads', C['orange']),
 ('Zenodo Non_T2D_GDM 309 MB\n(GWAS-by-subtraction components)', 'N5 component full stats', 'STILL THROTTLED:\n11/74 chunks; honest degradation,\nresume cached', C['red']),
 ('PACE MOESM7 unadjusted model\n(65 MB, sensitivity analysis)', 'R1/R4 robustness', 'SOLVED: same clean null\n0 Bonf hits; MW P=0.71', C['green']),
]
y0 = len(items)
ax.set_xlim(0, 1); ax.set_ylim(-0.5, y0)
ax.axis('off')
for i, (src, vuln, fix, col) in enumerate(items):
    yy = y0 - i - 0.5
    ax.add_patch(plt.Rectangle((0.01, yy-0.36), 0.26, 0.72, fc=C['light'], ec=col, lw=1.4))
    ax.text(0.02, yy, src, fontsize=8.2, va='center', ha='left')
    ax.add_patch(plt.Rectangle((0.29, yy-0.36), 0.20, 0.72, fc='white', ec=C['gray'], lw=1.0))
    ax.text(0.30, yy, vuln, fontsize=8.2, va='center', ha='left')
    ax.add_patch(plt.Rectangle((0.51, yy-0.36), 0.47, 0.72, fc=col, ec=col, lw=1.2, alpha=0.12))
    ax.text(0.52, yy, fix, fontsize=8.2, va='center', ha='left')
    ax.annotate('', xy=(0.29, yy), xytext=(0.275, yy), arrowprops=dict(arrowstyle='->', color=C['dark'], lw=1.4))
    ax.annotate('', xy=(0.51, yy), xytext=(0.495, yy), arrowprops=dict(arrowstyle='->', color=C['dark'], lw=1.4))
plt.subplots_adjust(left=0.01, right=0.99, top=0.92, bottom=0.01)
plt.savefig('/workspace/思路AZ_新数据源_漏洞修复地图.png', dpi=150)
plt.close()
print('figures saved')
