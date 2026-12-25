#!/usr/bin/env python3
"""R22 figure: coloc H4 per lead, maternal vs fetal, with p12 sensitivity."""
import json
import matplotlib
matplotlib.use('Agg')
from matplotlib import font_manager as fm
for _f in ('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc',
           '/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc'):
    try: fm.fontManager.addfont(_f)
    except Exception: pass
import matplotlib.pyplot as plt
plt.rcParams['font.sans-serif'] = ['Noto Sans CJK JP', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

d = json.load(open('/workspace/GDM_evidence_boundary_repo/results/R22_placental_coloc.json'))
res = d['results']
genes = [r['gene'] for r in res]
labels = [f"{r['gene']}\n({r['tag'][:3]})" for r in res]
h4 = [r['H4'] for r in res]
h46 = [r['H4_p12e6'] for r in res]

fig, ax = plt.subplots(figsize=(13.5, 5.6))
x = range(len(res))
colors = ['#c0392b' if h >= 0.8 else ('#e67e22' if h >= 0.15 else '#2c5f8a') for h in h4]
bars = ax.bar(x, h4, color=colors, width=0.62, zorder=3)
for i, (b, h, h6) in enumerate(zip(bars, h4, h46)):
    ax.text(i, h + 0.012, f"{h:.3f}", ha='center', fontsize=8.2, rotation=0 if h > 0.1 else 90,
            va='bottom' if h > 0.1 else 'bottom')
    ax.text(i, min(h + 0.05, 0.92), f"{h6:.2f}", ha='center', fontsize=7.2, color='#7f8c8d')
ax.axhline(0.8, color='#c0392b', lw=0.9, ls='--', zorder=2)
ax.text(len(res)-0.4, 0.815, 'H4=0.8', fontsize=8.5, color='#c0392b', ha='right')
ax.set_xticks(list(x)); ax.set_xticklabels(labels, fontsize=8.6)
ax.set_ylabel('coloc.abf 后验概率 H4', fontsize=11)
ax.set_ylim(0, 1.0)
ax.set_title('思路BE：Gu2025 GDM × EGG胎盘重量 coloc.abf 共定位后验（灰字=p12=1e-6敏感性）', fontsize=13)
ax.grid(axis='y', alpha=0.25, lw=0.5)
ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
out = '/workspace/思路BE_胎盘重量coloc共定位后验.png'
fig.savefig(out, dpi=150, facecolor='white')
print('saved', out)
