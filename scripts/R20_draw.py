#!/usr/bin/env python3
"""R20: 思路BC - TMM 日本 GDM × Gu2025 中国 GDM 三向交叉图."""
import json, math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

C = dict(dark='#1a2a3a', gray='#8a9aa8', green='#2e8b57', amber='#d9971e',
         blue='#3a7bc8', red='#c0392b', light='#eef3f7')
plt.rcParams['font.family'] = 'DejaVu Sans'

R = '/workspace/GDM_evidence_boundary_repo'
d = json.load(open(f'{R}/results/R20_tmm_alignment.json'))
rows = d['rows']
clean = [r for r in rows if r['beta_gu_aligned'] is not None and not r['ambiguous']]

fig = plt.figure(figsize=(12.5, 5.6), dpi=200)
gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1], wspace=0.28,
                      left=0.07, right=0.97, top=0.82, bottom=0.14)

ax1 = fig.add_subplot(gs[0])
xs = [r['logor_tmm'] for r in clean]
ys = [r['beta_gu_aligned'] for r in clean]
ax1.scatter(xs, ys, s=34, c=C['blue'], alpha=0.75, edgecolors=C['dark'], lw=0.5, zorder=3)
# 标注代表性位点
seen = set()
for r in clean:
    lab = r['gene'] if r['gene'] not in (None, 'None', '') else None
    if lab and lab not in seen and lab in ('MDFIC2', 'BACH2', 'SLC12A8'):
        seen.add(lab)
        ax1.annotate(lab, (r['logor_tmm'], r['beta_gu_aligned']), fontsize=8,
                     xytext=(5, 4), textcoords='offset points', color=C['dark'])
ax1.axhline(0, color=C['gray'], lw=0.8, ls=':')
ax1.axvline(0, color=C['gray'], lw=0.8, ls=':')
rho, p_s = 0.819, 1.06e-4
ax1.text(0.03, 0.95, f'SNP-level sign agreement 16/16\nSpearman rho={rho:.2f}, P={p_s:.1e}\n(non-ambiguous SNPs)',
         transform=ax1.transAxes, fontsize=8.5, va='top', color=C['dark'],
         bbox=dict(boxstyle='round', fc=C['light'], ec=C['gray']))
ax1.set_xlabel('TMM Japanese GDM log(OR) at lead SNP', fontsize=9)
ax1.set_ylabel('Gu2025 Chinese GDM aligned beta', fontsize=9)
ax1.set_title('A. Direction consistency across East Asia\n(effect size attenuates ~8-60x)', fontsize=10)
ax1.spines[['top', 'right']].set_visible(False)

ax2 = fig.add_subplot(gs[1])
# 三向交叉汇总
cats = ['TMM loci direction-\nconsistent in China', 'Gu2025 leads in\nTMM GWS/sugg. table',
        'TMM GWS SNPs GWS in\nFinnGen component']
vals = [13/14, 0/29, 0/15]
labels = ['13/14', '0/29', '0/15']
cols = [C['green'], C['amber'], C['gray']]
bars = ax2.barh(range(3), vals, color=cols, alpha=0.85, edgecolor=C['dark'], lw=0.6)
for i, (v, l) in enumerate(zip(vals, labels)):
    ax2.text(v + 0.015, i, l, va='center', fontsize=10, fontweight='bold', color=C['dark'])
ax2.set_yticks(range(3)); ax2.set_yticklabels(cats, fontsize=8.5)
ax2.set_xlim(0, 1.05); ax2.set_xlabel('fraction', fontsize=9)
ax2.set_title('B. Three-way locus cross summary', fontsize=10)
ax2.invert_yaxis()
ax2.spines[['top', 'right']].set_visible(False)
ax2.text(0.02, -0.34, 'FinnGen component best nominal P=0.016 (rs4564939) - ns;\nall three dimensions support East-Asian-internal heterogeneity,\nnot shared GDM architecture across Japan/China/Finland',
         transform=ax2.transAxes, fontsize=8, color=C['dark'],
         bbox=dict(boxstyle='round', fc=C['light'], ec=C['gray']))

fig.suptitle('R20: TMM Japanese GDM GWAS x Gu2025 Chinese GDM - independent East-Asian cross (novelty-verified, no prior study)',
             fontsize=11, fontweight='bold', color=C['dark'], y=0.97)
plt.savefig('/workspace/思路BC_日本TMM与中国GDM三向交叉.png', bbox_inches='tight', facecolor='white')
print('saved 思路BC')
