#!/usr/bin/env python3
"""R21 figure: orthogonal placental-weight cross (maternal vs fetal)."""
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats

from matplotlib import font_manager as fm
for _f in ('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc',
           '/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc'):
    try:
        fm.fontManager.addfont(_f)
    except Exception as e:
        print('font warn', e)
plt.rcParams['font.sans-serif'] = ['Noto Sans CJK JP', 'Noto Sans CJK SC', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

d = json.load(open('/workspace/GDM_evidence_boundary_repo/results/R21_placental_weight.json'))
leads = d['leads']

xs_m, ys_m, lab_m, sig_m = [], [], [], []
xs_f, ys_f, lab_f, sig_f = [], [], [], []
for rs, rec in leads.items():
    gu = rec.get('gu_beta')
    if gu is None:
        continue
    for tag, xs, ys, lab, sig in (('maternal', xs_m, ys_m, lab_m, sig_m),
                                  ('fetal', xs_f, ys_f, lab_f, sig_f)):
        r = rec[tag]['lead_row']
        if r and r.get('sign') is not None and r.get('beta') is not None:
            b = r['beta'] * r['sign']
            xs.append(gu); ys.append(b); lab.append(rec['gene'])
            sig.append(r['p'] < 0.05/20)

fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.4))
for ax, xs, ys, lab, sig, title, rho in (
    (axes[0], xs_m, ys_m, lab_m, sig_m, '母体基因型 (n=61,228)', 'ρ=0.673, P=0.033'),
    (axes[1], xs_f, ys_f, lab_f, sig_f, '胎儿基因型 (n=65,405)', 'ρ=-0.347, P=0.33'),
):
    for x, y, l, s in zip(xs, ys, lab, sig):
        ax.scatter(x, y, s=70 if s else 36, color='#c0392b' if s else '#2c5f8a',
                   zorder=3, edgecolor='white', linewidth=0.6)
        ax.annotate(l, (x, y), fontsize=8.5, xytext=(4, 4), textcoords='offset points',
                    color='#c0392b' if s else '#444444', zorder=4)
    ax.axhline(0, color='#999999', lw=0.8, ls='--')
    ax.axvline(0, color='#999999', lw=0.8, ls='--')
    ax.set_xlabel('Gu2025 GDM 母体血糖效应 β (对齐等位基因)', fontsize=10.5)
    ax.set_ylabel('EGG 胎盘重量 β (对齐等位基因)', fontsize=10.5)
    ax.set_title(title, fontsize=12)
    ax.text(0.03, 0.97, 'Spearman ' + rho, transform=ax.transAxes, fontsize=10.5,
            va='top', ha='left', bbox=dict(fc='#fdf6ec', ec='#d8a858', alpha=0.9, boxstyle='round,pad=0.35'))
    ax.grid(alpha=0.25, lw=0.5)

axes[0].text(0.97, 0.03, '红点=20检验Bonferroni显著(α=0.0025)', transform=axes[0].transAxes,
             fontsize=9, ha='right', va='bottom', color='#c0392b')
fig.suptitle('思路BD：Gu2025 GDM lead × EGG胎盘重量GWAS正交交叉（第五独立维度）', fontsize=13.5, y=0.99)
fig.tight_layout(rect=(0, 0, 1, 0.94))
out = '/workspace/思路BD_GDM lead与胎盘重量GWAS正交交叉.png'
fig.savefig(out, dpi=150, facecolor='white')
print('saved', out)
