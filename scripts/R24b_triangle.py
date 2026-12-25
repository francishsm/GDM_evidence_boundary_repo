# -*- coding: utf-8 -*-
"""R24b: 母胎相反架构三角图（GDM × 胎盘重量 × 出生体重，主稿候选 Figure）— v2 修复布局."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
for _f in ('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc',
           '/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc'):
    try:
        fm.fontManager.addfont(_f)
    except Exception as e:
        print('font warn', e)
plt.rcParams['font.sans-serif'] = ['Noto Sans CJK JP', 'Noto Sans CJK SC', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

C_POS = '#c0392b'
C_NEG = '#2e86de'
C_TXT = '#333333'

tri = json.load(open('/workspace/GDM_evidence_boundary_repo/results/R24_triangular_architecture.json'))

traits = [('gdm_maternal_glycemia', 'GDM\n母体血糖\n(n=79,869)'),
          ('pw_maternal', '胎盘重量\n母体基因型\n(n=61,228)'),
          ('pw_fetal', '胎盘重量\n胎儿基因型\n(n=65,405)'),
          ('bw_maternal', '出生体重\n母体基因型\n(n=197,948)'),
          ('bw_fetal', '出生体重\n胎儿基因型\n(n=297,350)')]
genes = [('CDKAL1', 'rs9348441'), ('GLIS3', 'rs10758593')]

fig = plt.figure(figsize=(12.5, 7.0))

# ---------- Panel A: beta matrix ----------
axA = fig.add_axes([0.11, 0.34, 0.48, 0.50])
axA.set_xlim(-0.9, 4.5)
axA.set_ylim(2.8, -1.8)
axA.set_autoscale_on(False)
for xi, (key, lab) in enumerate(traits):
    axA.text(xi, -0.85, lab, ha='center', va='top', fontsize=8.0, color=C_TXT, linespacing=1.4)
for gi, (g, rs) in enumerate(genes):
    y = gi * 2.0
    axA.text(-0.85, y, f'{g}\n({rs})', ha='right', va='center', fontsize=9.5,
             color=C_TXT, fontweight='bold', linespacing=1.4)
    rec = tri[g]
    for xi, (key, _) in enumerate(traits):
        e = rec[key]
        b, p = e['beta'], e['p']
        c = C_POS if b > 0 else C_NEG
        sz = 120 + 700 * min(1.0, (-np.log10(max(p, 1e-320))) / 40)
        axA.scatter(xi, y, s=sz, c=c, alpha=0.88, edgecolors='white', linewidths=1.2, zorder=3)
        star = ''
        if p < 1e-6:
            star = '***'
        elif p < 0.0025:
            star = '**'
        elif p < 0.05:
            star = '*'
        axA.text(xi, y + 0.42, f'{b:+.4f}', ha='center', va='top', fontsize=7.8, color=C_TXT, zorder=4)
        if star:
            axA.text(xi, y - 0.30, star, ha='center', va='bottom', fontsize=9.5, color=C_TXT, zorder=4)
axA.set_yticks([])
axA.set_xticks([])
for sp in axA.spines.values():
    sp.set_visible(False)
axA.set_title('A. 三性状 × 母/胎双模型 lead 级 β 矩阵（统一对齐发现效应等位）',
              fontsize=10.5, color=C_TXT, pad=58, loc='left')
axA.text(0.02, 1.01, '*P<0.05   **P<0.0025 (Bonferroni, 20 检验)   ***P<1e-6',
         transform=axA.transAxes, fontsize=8.0, color='#777777', ha='left', va='bottom')

# ---------- Panel B: regional Spearman rho ----------
axB = fig.add_axes([0.735, 0.36, 0.19, 0.46])
pairs = [('gdm_vs_pw', 'GDM×PW'), ('gdm_vs_bw', 'GDM×BW'), ('pw_vs_bw', 'PW×BW')]
colors_cd = ['#2e86de', '#2e86de', '#c0392b']
yt, yl = [], []
for gi, (g, rs) in enumerate(genes):
    reg = tri[g]['regional']
    base = gi * 4.0
    axB.text(0.0, base - 0.85, g, fontsize=8.8, color=C_TXT, fontweight='bold',
             ha='left', va='center', transform=axB.get_yaxis_transform())
    for pi, (k, lab) in enumerate(pairs):
        rho = reg[k]['rho']
        c = colors_cd[pi]
        y = base + pi * 1.0
        axB.barh(y, rho, height=0.6, color=c, alpha=0.85)
        axB.text(rho + (0.04 if rho >= 0 else -0.04), y, f'{rho:+.3f}',
                 va='center', ha='left' if rho >= 0 else 'right', fontsize=7.5, color=C_TXT)
        yt.append(y); yl.append(lab)
axB.axvline(0, color='#999999', lw=0.8)
axB.set_xlim(-0.8, 0.8)
axB.set_ylim(-1.4, 7.4)
axB.set_yticks(yt)
axB.set_yticklabels(yl, fontsize=8.2)
axB.invert_yaxis()
axB.tick_params(axis='y', length=0)
axB.set_xlabel('区域 Spearman ρ（±500 kb）', fontsize=8.5)
for sp in ('top', 'right'):
    axB.spines[sp].set_visible(False)
axB.set_title('B. 区域级跨表型相关', fontsize=10, color=C_TXT, loc='left', pad=10)

# ---------- bottom note ----------
fig.text(0.06, 0.115,
         'C. 核心模式：CDKAL1 风险等位在母体暴露下升高母体血糖（β=+0.2529），并在胎儿基因型下降低胎盘重量（β=−0.0237，P=9.4e-05）\n'
         '与出生体重（β=−0.0503，P=2.3e-30），呈现「母体暴露↑ / 胎儿基因型↓」相反架构；区域级两胎儿表型同向（ρ=+0.535），\n'
         '且共同与母体血糖反向（ρ=−0.425 / −0.561）。GLIS3 呈「母体机制候选」谱：母体 PW 同向（β=+0.0176，P=0.0021），\n'
         '胎儿模型无信号，出生体重弱负向。全部为描述性正交交叉（EGG 欧洲 ancestry），非独立复制、非因果推断。',
         ha='left', va='top', fontsize=8.6, color=C_TXT, linespacing=1.6)

out = '/workspace/思路BG_母胎相反架构三角验证.png'
fig.savefig(out, dpi=200, facecolor='white')
print('saved', out)
