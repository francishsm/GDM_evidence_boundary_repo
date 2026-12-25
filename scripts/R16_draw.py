"""R16 figures: (1) component decomposition + maternal/fetal effects; (2) FinnGen update + SMR/PWAS."""
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
plt.rcParams['font.sans-serif'] = ['DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

D = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
D14, D16 = f'{D}/r14', f'{D}/r16'
C = dict(red='#c0392b', orange='#e67e22', green='#1e8e5a', blue='#2563a8', purple='#7d5ba6',
         gray='#8a8f98', dark='#1c2733', light='#eef2f6', teal='#0e7c7b')

# ---------- Figure 1 ----------
fetal = json.load(open(f'{D16}/R16_fetal_vs_maternal.json'))
mat = {r['rsid']: r for r in json.load(open(f'{D14}/R14_egg_cross_trait.json'))
       ['datasets']['EGG_maternal_birthweight_2019']['rows']}
cls = json.load(open(f'{D16}/R16_component_classification.json'))
comp = {r['rsid']: r for r in fetal['rows']}
order = ['GLIS3', 'PAX4', 'SLC30A8', 'KCNJ11', 'MTNR1B', 'DGKB', 'CDKAL1', 'PCSK1', 'FOXA2', 'NUDT5', 'MYO5C']
grp = {'MTNR1B': ('T2D-independent', C['green']), 'GLIS3': ('T2D-dependent', C['orange']),
       'KCNJ11': ('T2D-dependent', C['orange']), 'DGKB': ('T2D-dependent', C['orange']),
       'CDKAL1': ('T2D-dependent', C['orange']), 'NUDT5': ('T2D-dependent', C['orange'])}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 6.2))
fig.suptitle('Round 16: GDM component decomposition (GWAS-by-subtraction) and maternal-vs-fetal effects at 11 leads',
             fontsize=11.5, fontweight='bold', y=0.985)
# Panel A classification
ax1.set_title('A. Lead classification by T2D-independent vs T2D-dependent GDM components', fontsize=9.5, fontweight='bold', pad=8)
ax1.set_xlim(0, 1); ax1.set_ylim(0, 1); ax1.axis('off')
y = 0.955
ax1.text(0.02, y, 'lead', fontsize=8, fontweight='bold', color=C['dark'])
ax1.text(0.30, y, 'component assignment (MOESM1 S1/S3/S4/S5)', fontsize=8, fontweight='bold', color=C['dark'])
y -= 0.075
for g in order:
    lab, col = grp.get(g, ('neither component lead', C['gray']))
    ax1.add_patch(Rectangle((0.01, y - 0.048), 0.98, 0.062, facecolor=C['light'], edgecolor=col, lw=1.1))
    ax1.text(0.03, y - 0.012, g, fontsize=8.3, fontweight='bold', color=col, va='center')
    ax1.text(0.30, y - 0.012, lab, fontsize=8.2, color=C['dark'], va='center')
    y -= 0.0685
ax1.text(0.01, 0.005, 'Only MTNR1B rs10466351 is a replication-stage GWS lead of the T2D-independent\n(pregnancy-specific) component (P=8.8e-78); 5 loci belong to the T2D-dependent component.',
         fontsize=7.4, color=C['gray'], va='bottom')

# Panel B maternal vs fetal paired z
ax2.set_title('B. Signed z vs maternal-effect vs fetal-effect birth weight (EGG)', fontsize=9.5, fontweight='bold', pad=8)
xs, labels = [], []
for i, g in enumerate(order):
    r = comp.get({l['gene']: l['rsid'] for l in fetal['rows']}.get(g, ''), None)
xs_order = list(range(len(order)))
for i, g in enumerate(order):
    rsid = [l['rsid'] for l in fetal['rows'] if l['gene'] == g][0]
    r = comp[rsid]
    m = mat.get(rsid, {})
    if r['status'] == 'OK' and m.get('status') == 'OK':
        ax2.plot([i - 0.14, i + 0.14], [m['z_egg'], r['z_fetal']], color=C['gray'], lw=0.9, zorder=1)
        ax2.scatter(i - 0.14, m['z_egg'], s=26, color=C['blue'], zorder=3, label='maternal effect' if i == 0 else '')
        ax2.scatter(i + 0.14, r['z_fetal'], s=26, color=C['purple'], zorder=3, label='fetal effect' if i == 0 else '')
ax2.axhline(0, color=C['dark'], lw=0.7)
ax2.set_xticks(xs_order)
ax2.set_xticklabels(order, rotation=45, ha='right', fontsize=7.8)
ax2.set_ylabel('signed z (GDM discovery effect allele)', fontsize=8.5)
ax2.legend(fontsize=7.6, frameon=False, loc='upper right')
ax2.text(0.02, 0.03, 'maternal: 8/10 direction, rho=+0.442 (P=0.20)\nfetal: 1/10 direction (P=0.021), rho=-0.794 (P=0.0061)\nOpposite-sign architecture = intrauterine maternal-exposure pattern\n(Warrington 2019 / deCODE 2021 prior art; descriptive, not causal).',
         transform=ax2.transAxes, fontsize=7.4, color=C['gray'], va='bottom')
plt.tight_layout(rect=[0, 0, 1, 0.955])
plt.savefig('/workspace/思路AV_GDM组分分解与母胎效应分解.png', dpi=300, facecolor='white')
plt.close()

# ---------- Figure 2 ----------
ph = json.load(open(f'{D}/r15/R15_fg_phewas.json'))
eps = [e for e in ph['endpoints'] if e['status'] == 'OK']
preg = [e for e in eps if e['endpoint'].startswith(('O15', 'GEST'))]
meta = [e for e in eps if not e['endpoint'].startswith(('O15', 'GEST'))]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 6.0))
fig.suptitle('Round 16: FinnGen R13 PheWAS update (13/15 endpoints) and component SMR/PWAS support',
             fontsize=11.5, fontweight='bold', y=0.985)
ax1.set_title('A. Nominal-hit counts per FinnGen endpoint (of 10 evaluable leads)', fontsize=9.5, fontweight='bold', pad=8)
names = [e['endpoint'] for e in eps] + ['MEAN pregnancy', 'MEAN metabolic']
vals = [e.get('n_nominal', 0) for e in eps]
names2 = [e['endpoint'] for e in eps]
cols = [C['blue'] if e['endpoint'].startswith(('O15', 'GEST')) else C['orange'] for e in eps]
ax1.barh(range(len(eps)), vals, color=cols, height=0.62)
ax1.set_yticks(range(len(eps)))
ax1.set_yticklabels(names2, fontsize=7.3)
ax1.invert_yaxis()
ax1.axvline(0.5, color=C['gray'], lw=0.7, ls='--')
ax1.set_xlabel('leads with nominal P<0.05', fontsize=8.3)
ax1.text(0.98, 0.02, f"pregnancy: {len(preg)} endpoints, mean {sum(e['n_nominal'] for e in preg)/max(1,len(preg)):.2f}\n"
                    f"metabolic: {len(meta)} endpoints, mean {sum(e['n_nominal'] for e in meta)/max(1,len(meta)):.2f}\n"
                    f"GEST_DIABETES & PLAC_PRAEVIA: failed (GCS 502)",
         transform=ax1.transAxes, fontsize=7.2, color=C['gray'], ha='right', va='bottom')

ax2.set_title('B. SMR/PWAS support of candidate genes in the two GDM components', fontsize=9.5, fontweight='bold', pad=8)
rows = [
    ('PCSK1', 'PWAS GDM Z=-11.8 / indep Z=-10.5 / dep Z=+2.4', C['green']),
    ('CAMK1D', 'SMR dep P=4.2e-18; indep P=0.025-0.030', C['orange']),
    ('KCNJ11', 'SMR dep P=2.4e-16; indep P=0.88', C['orange']),
    ('NUDT5', 'SMR dep P=4.1e-7; PWAS mixed sign', C['orange']),
    ('GLIS3', 'SMR dep P=0.26; indep P=0.66', C['gray']),
    ('CDKAL1', 'SMR dep P=0.12; indep P=0.43', C['gray']),
    ('MYO5C', 'SMR dep P=0.053; indep P=0.53', C['gray']),
]
y = 0.9
ax2.text(0.03, y + 0.05, 'gene', fontsize=8, fontweight='bold', color=C['dark'])
ax2.text(0.20, y + 0.05, 'component-level omics support', fontsize=8, fontweight='bold', color=C['dark'])
for g, txt, col in rows:
    ax2.add_patch(Rectangle((0.01, y - 0.09), 0.98, 0.115, facecolor=C['light'], edgecolor=col, lw=1.0))
    ax2.text(0.03, y - 0.028, g, fontsize=8.2, fontweight='bold', color=col)
    ax2.text(0.20, y - 0.028, txt, fontsize=7.8, color=C['dark'])
    y -= 0.135
ax2.axis('off'); ax2.set_xlim(0, 1); ax2.set_ylim(0, 1)
ax2.text(0.01, 0.005, 'Only PCSK1 carries protein-level support inside the pregnancy-specific component;\nother candidates are supported mainly in the T2D-dependent component.',
         fontsize=7.4, color=C['gray'], va='bottom')
plt.tight_layout(rect=[0, 0, 1, 0.955])
plt.savefig('/workspace/思路AW_FinnGen更新与组分多组学支撑.png', dpi=300, facecolor='white')
plt.close()
print('figures saved')
