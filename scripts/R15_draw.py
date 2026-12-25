# -*- coding: utf-8 -*-
"""R15 figures: AT FinnGen pregnancy PheWAS; AU GLIS3 imprinting/evidence integration."""
import json, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

D = os.path.dirname(os.path.abspath(__file__))
OUT = "/workspace"
plt.rcParams.update({"font.size": 8.5, "font.family": "DejaVu Sans", "axes.grid": False})
C = {"blue": "#2563eb", "orange": "#ea580c", "green": "#059669", "red": "#dc2626",
     "gray": "#64748b", "light": "#f1f5f9", "dark": "#0f172a"}

phe = json.load(open(f"{D}/R15_fg_phewas.json"))
eps = [e for e in phe['endpoints'] if e.get('status') == 'OK']
imp = json.load(open(f"{D}/R15_imprint.json"))

# ---------- AT ----------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 6.4), gridspec_kw={"width_ratios": [1.15, 1]})
labels = [e['label'].replace(' (non-pregnancy control)', '*').replace(' (positive control)', '+') for e in eps]
y = np.arange(len(eps))
dirv = [e['n_same_direction'] for e in eps]
nomv = [e['n_nominal'] for e in eps]
cols = [C['green'] if e['group'] == 'pregnancy' else C['blue'] for e in eps]
ax1.barh(y - 0.19, dirv, 0.36, color=cols, label='Same direction / 10')
ax1.barh(y + 0.19, nomv, 0.36, color=C['orange'], label='Nominal P<0.05 / 10')
ax1.set_yticks(y); ax1.set_yticklabels(labels, fontsize=7.6); ax1.invert_yaxis()
ax1.set_xlim(0, 11); ax1.set_xlabel('Number of 11 GDM leads (exact rsID)')
ax1.set_title('A. FinnGen R13 pregnancy & metabolic PheWAS', fontsize=10, fontweight='bold', pad=10)
ax1.legend(fontsize=7.6, loc='lower right')
ax1.grid(axis='x', alpha=0.25)
ax1.text(0.02, -1.9, 'Green = pregnancy phenotypes; Blue = non-pregnancy metabolic controls (*);\n'
                     '+ = GDM positive control. Exact-rsID lookup only (no LD proxies).',
         fontsize=7.4, color=C['gray'])
ax1.set_ylim(len(eps) + 0.6, -2.6)

gs = phe['group_summary']
n_preg = sum(1 for e in eps if e['group']=='pregnancy')
n_met = sum(1 for e in eps if e['group']=='metabolic')
groups = [f'Pregnancy\n({n_preg} endpoints)', f'Non-pregnancy\nmetabolic ({n_met})']
x = np.arange(2); w = 0.35
ax2.bar(x - w/2, [gs['pregnancy_mean_dir'], gs['metabolic_mean_dir']], w, color=C['green'], label='Mean same-direction / 10')
ax2.bar(x + w/2, [gs['pregnancy_mean_nominal'], gs['metabolic_mean_nominal']], w, color=C['orange'], label='Mean nominal P<0.05 / 10')
ax2.set_xticks(x); ax2.set_xticklabels(groups, fontsize=8.5)
ax2.set_ylabel('Mean across endpoints')
ax2.set_ylim(0, 10.5)
ax2.set_title('B. Pregnancy vs metabolic specificity', fontsize=10, fontweight='bold', pad=10)
ax2.legend(fontsize=7.6)
ax2.grid(axis='y', alpha=0.25)
for i, (a, b) in enumerate(zip([gs['pregnancy_mean_dir'], gs['metabolic_mean_dir']],
                               [gs['pregnancy_mean_nominal'], gs['metabolic_mean_nominal']])):
    ax2.text(i - w/2, a + 0.15, f'{a:.1f}', ha='center', fontsize=8)
    ax2.text(i + w/2, b + 0.15, f'{b:.1f}', ha='center', fontsize=8)
plt.tight_layout()
plt.savefig(f"{OUT}/思路AT_FinnGen妊娠并发症PheWAS.png", dpi=200, bbox_inches='tight')
plt.close()

# ---------- AU ----------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.8), gridspec_kw={"width_ratios": [1, 1.15]})
cands = imp['candidates']
ax1.axis('off')
ax1.set_title('A. Imprinted-gene screen among 11 GDM lead genes', fontsize=10, fontweight='bold', pad=10)
ax1.text(0.03, 0.96, 'Geneimprint Homo sapiens Imprinted catalogue: n=131 genes\n'
                     'Background ~131/19,000 = 0.69%; expected in 11 = 0.076',
         fontsize=8, color=C['gray'], transform=ax1.transAxes, va='top')
xx = 0.04; yy = 0.72
for i, g in enumerate(cands):
    col = C['orange'] if g in imp['candidate_hits'] else C['gray']
    ax1.add_patch(Rectangle((xx + (i % 4) * 0.235, yy - (i // 4) * 0.16), 0.21, 0.115,
                            facecolor='#fff7ed' if g in imp['candidate_hits'] else C['light'],
                            edgecolor=col, lw=1.0, transform=ax1.transAxes))
    ax1.text(xx + (i % 4) * 0.235 + 0.105, yy - (i // 4) * 0.16 + 0.057, g,
             ha='center', va='center', fontsize=8.5, fontweight='bold' if g in imp['candidate_hits'] else 'normal',
             color=col, transform=ax1.transAxes)
ax1.text(0.03, 0.14, '1/11 = GLIS3 (paternally expressed, placenta-specific maternally methylated DMR;\n'
                     'Monk 2012 PMID 22894909; PLOS Genet 2015 PMC4636177). Hypergeom P=0.073 (not significant).',
         fontsize=7.8, color=C['red'], transform=ax1.transAxes)
ax1.set_xlim(0, 1); ax1.set_ylim(0, 1)

ax2.axis('off')
ax2.set_title('B. GLIS3 convergent (hypothesis-generating) evidence chain', fontsize=10, fontweight='bold', pad=10)
rows = [
    ('GenDiP EAS / EUR GDM', 'GLIS3 direction-concordant in both (EAS H4=0.75)', C['green']),
    ('EGG maternal BW / PW', 'BW P=2.0e-4; placental weight P=2.1e-3', C['green']),
    ('ENCODE4 placental H3K27ac', 'active mark within 2 kb of rs10758593', C['green']),
    ('ENCODE4 placental Hi-C', 'loop to GLIS3 TSS (19 kb)', C['blue']),
    ('Placental imprinting', 'paternal expression + placenta-specific DMR', C['orange']),
    ('Placental molecular coloc', ' Peng 2018 n=149: no robust H4 (prior-sensitive)', C['red']),
]
yy = 0.93
for a, b, col in rows:
    ax2.add_patch(Rectangle((0.02, yy - 0.095), 0.96, 0.115, facecolor=C['light'], edgecolor=col, lw=0.9, transform=ax2.transAxes))
    ax2.text(0.04, yy - 0.036, a, fontsize=8, fontweight='bold', color=col, transform=ax2.transAxes)
    ax2.text(0.04, yy - 0.079, b, fontsize=7.6, color=C['dark'], transform=ax2.transAxes)
    yy -= 0.132
ax2.text(0.02, 0.03, 'Boundary: convergent lines are hypothesis-generating only;\nno causal placental mechanism or GDM-specific imprinting is claimed.',
         fontsize=7.6, color=C['gray'], transform=ax2.transAxes)
ax2.set_xlim(0, 1); ax2.set_ylim(0, 1)
plt.tight_layout()
plt.savefig(f"{OUT}/思路AU_GLIS3印记与胎盘证据整合.png", dpi=200, bbox_inches='tight')
plt.close()
print('figures done')
