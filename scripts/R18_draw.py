"""R18 figure: component nominal verification of GDM lead classification.
Panels:
 A. 11 leads: nominal -log10(P) in discovery T2D-independent component
    (horizontal bars; 5e-8 line), colored by R16 classification.
 B. Table S1 replication-stage component leads sanity check (paper P vs file P).
"""
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

REPO = '/workspace/GDM_evidence_boundary_repo'
d = json.load(open(os.path.join(REPO, 'results/R18_component_nominal_verify.json')))
cls = json.load(open(os.path.join(REPO, 'results/R18_classification_fixed.json')))
cat_fixed = {r['gene']: r['classification_fixed'] for r in cls['leads']}

C = dict(green='#2e8b57', amber='#d9a441', gray='#9aa5ab', dark='#22333b',
         light='#eef3f5', red='#c0504d', blue='#3f7cac')

def cat(gene):
    k = cat_fixed.get(gene, '')
    if 'independent' in k: return ('pregnancy-specific component locus', C['green'])
    if 'dependent' in k: return ('T2D-dependent locus', C['amber'])
    if 'undetermined' in k: return ('undetermined (insufficient power)', C['blue'])
    return ('not a component GWS locus', C['gray'])

leads = d['leads_nominal']
genes = {v['gene']: v for v in leads.values()}
order = ['MTNR1B','GLIS3','KCNJ11','DGKB','CDKAL1','NUDT5','PAX4','SLC30A8','PCSK1','FOXA2','MYO5C']
order = [g for g in order if g in genes] + [g for g in genes if g not in order]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 6.2), gridspec_kw=dict(width_ratios=[1.35, 1]))
fig.suptitle('R18  Component-level nominal verification from full GWAS-by-subtraction summary statistics', fontsize=11.5, fontweight='bold', y=0.97)

# Panel A
y = 0
for g in order:
    v = genes[g]
    lp = -np.log10(max(v['pval'], 1e-320))
    _, col = cat(g)
    ax1.barh(y, lp, color=col, edgecolor=C['dark'], lw=0.6, height=0.62)
    ax1.text(lp + 0.12, y, f"p={v['pval']:.2g}" if v['pval'] >= 1e-12 else f"p={v['pval']:.2e}", va='center', fontsize=7.8, color=C['dark'])
    ax1.text(-0.55, y, g, va='center', ha='right', fontsize=8.5, fontweight='bold', color=C['dark'])
    y += 1
ax1.axvline(7.3, color=C['red'], ls='--', lw=1.2)
ax1.text(7.5, y - 0.45, 'GWS (P=5e-8)', fontsize=7.6, color=C['red'], va='top')
ax1.set_xlim(-0.6, max(10.5, max(-np.log10(max(v['pval'], 1e-320)) for v in genes.values()) + 2.2))
ax1.set_ylim(-1.6, y - 0.3)
ax1.set_yticks([])
ax1.set_xlabel('-log10 P (nominal, discovery Non_T2D component)', fontsize=8.5)
ax1.spines[['top', 'right', 'left']].set_visible(False)
ax1.set_title('A. 11 Gu2025 lead variants in the T2D-independent component', fontsize=9.3)
ax1.text(-0.55, -1.25, 'green = pregnancy-specific component locus (MTNR1B, PCSK1); amber = T2D-dependent; blue = UNDETERMINED (FOXA2 nom. P=5.0e-5; PAX4 absent)\nbuild-corrected classification; undetermined = insufficient power, NOT evidence of exclusion',
         fontsize=7.2, color=C['dark'], va='center', ha='left')

# Panel B: S1 replication sanity (paper P vs component-file P) where matched
s1 = d['s1_replication_component']
def fnum(x):
    try: return float(x)
    except (TypeError, ValueError): return None
matched = [r for r in s1 if r['component_file'] and r['component_file']['pval'] and fnum(r['paper']['p'])]
if matched:
    xs = [-np.log10(fnum(r['paper']['p'])) for r in matched]
    ys = [-np.log10(r['component_file']['pval']) for r in matched]
    ax2.scatter(xs, ys, s=26, color=C['blue'], edgecolor=C['dark'], lw=0.5, alpha=0.85, zorder=3)
    lim = max(max(xs + ys) + 1, 10)
    ax2.plot([0, lim], [0, lim], color=C['gray'], lw=1, zorder=2)
    ax2.set_xlim(0, lim); ax2.set_ylim(0, lim)
    ax2.set_xlabel('-log10 P  (Table S1, paper)', fontsize=8.5)
    ax2.set_ylabel('-log10 P  (full summary file)', fontsize=8.5)
    ax2.set_title(f'B. S1 replication leads vs discovery file ({len(matched)} shared)\nnear-diagonal = FinnGen sample overlap between stages', fontsize=9.3)
    keep = {'rs10466351', 'rs10830963', 'rs7712766'}
    for r, x, yy in zip(matched, xs, ys):
        if r['rs'] in keep:
            ax2.annotate(r['rs'], (x, yy), fontsize=6.8, xytext=(3, 3), textcoords='offset points')
else:
    ax2.text(0.5, 0.5, 'no shared rsIDs between replication\ncomponent file and Table S1\n(discovery = FinnGen; replication = Elliott/Mahajan)',
             ha='center', va='center', fontsize=8.5, transform=ax2.transAxes)
    ax2.set_title('B. Sanity check: none matched', fontsize=9.3)

plt.tight_layout(rect=[0, 0.01, 1, 0.94])
out = '/workspace/思路BA_组分全量统计定点校验.png'
plt.savefig(out, dpi=200)
print('saved', out)
