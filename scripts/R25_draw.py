# -*- coding: utf-8 -*-
"""R25 draw v4: 等位基序 + 胰岛3D枢纽 + rs9348441 五祖先验证 思路BI图."""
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

C_TXT = '#333333'
fig = plt.figure(figsize=(13.6, 10.2))

# ---------- Panel A: 等位基序相对分差 ----------
ax = fig.add_axes([0.070, 0.70, 0.44, 0.24])
picks = [
    ('rs9348441', 'A', 'HNF4A', -2.16),
    ('rs6476839', 'C', 'HNF4A', -1.56),
    ('rs6476839', 'C', 'GLIS3', -1.16),
    ('rs10758593', 'A', 'FOXA2', -1.74),
    ('rs10758593', 'A', 'PAX6', -0.87),
    ('rs9350271', 'A', 'Twist2', -3.40),
    ('rs9350271', 'A', 'HNF4A', -0.54),
]
for i, (rs, alt, tf, dlt) in enumerate(picks):
    c = '#c0392b' if dlt < -1.5 else ('#e67e22' if dlt < -0.8 else '#f0ad4e')
    ax.bar(i, dlt, width=0.62, color=c, edgecolor='#555555', lw=0.6, zorder=3)
    ax.text(i, dlt - 0.10, f'{dlt:+.2f}', ha='center', va='top', fontsize=7.4, color=C_TXT, zorder=4)
ax.axhline(0, color='#333333', lw=0.8)
ax.set_xticks(range(len(picks)))
ax.set_xticklabels([f'{rs}\n{alt}等位\n{tf}' for rs, alt, tf, _ in picks], fontsize=6.8, linespacing=1.3)
ax.set_ylabel('Δ log-odds (等位 − 参考)', fontsize=8.5)
ax.set_ylim(-3.75, 0.3)
ax.set_title('A  JASPAR 2024 等位基序扫描：风险等位破坏 β 细胞 TF 基序', fontsize=10, color=C_TXT, loc='left')
for sp in ('top', 'right'):
    ax.spines[sp].set_visible(False)
fig.text(0.070, 0.615,
         '注：rs9348441 EA=A、rs10758593 EA=A 为 Gu2025 发现（风险）等位；rs6476839 EA=A（β=-0.1794，保护）保留最强 HNF4A 结合；\n'
         'rs9350271 EA=A 对 Twist2/Neurod2 基序破坏最强。基序打分为参考序列窗口扫描，属描述性注释。',
         fontsize=7.2, color='#666666', linespacing=1.5, va='top')

# ---------- Panel B: GLIS3 增强子枢纽 EHUB_1261 ----------
ax2 = fig.add_axes([0.560, 0.625, 0.410, 0.315])
ax2.set_xlim(0, 10); ax2.set_ylim(0, 10)
ax2.axis('off')
ax2.set_title('B  胰岛 3D 增强子枢纽 EHUB_1261（Miguel-Escalada 2019）', fontsize=10, color=C_TXT, loc='left')
ax2.add_patch(plt.Rectangle((0.3, 2.5), 9.4, 6.6, facecolor='#f4f8fb', edgecolor='#7da7c4', lw=1.2, ls='--'))
ax2.text(0.6, 9.35, 'EHUB_1261（chr9:3,242,323-4,361,627；84 个增强子）', fontsize=8.0, color='#33627e')
baits = [
    (1.55, 7.8, 'RFX3\nbait'),
    (3.35, 7.8, 'RP11-252M18.3\nbait'),
    (5.15, 7.8, 'GLIS3-AS1\nbait'),
    (7.65, 7.8, 'GLIS3 启动子\nbaits ×3'),
]
for x, y, lab in baits:
    ax2.add_patch(plt.Rectangle((x - 0.80, y - 0.55), 1.60, 1.10, facecolor='#dceaf3', edgecolor='#33627e', lw=1.0))
    ax2.text(x, y, lab, ha='center', va='center', fontsize=7.2, color='#22495e', linespacing=1.3)
ax2.add_patch(plt.Rectangle((2.5, 4.0), 5.0, 1.5, facecolor='#4daf4a', edgecolor='#2d6a2d', lw=1.0, alpha=0.92))
ax2.text(5.0, 4.95, 'chr9:4,289,732-4,290,973', ha='center', va='center', fontsize=8.4, color='white', fontweight='bold')
ax2.text(5.0, 4.42, 'Active_enhancers_I ＋ 胰岛 ATAC 峰', ha='center', va='center', fontsize=7.4, color='#eaffea')
for x, rs in [(3.4, 'rs4237150'), (5.0, 'rs10116772'), (6.6, 'rs6476839')]:
    ax2.plot([x, x], [4.0, 5.5], color='#ffffff', lw=0.7)
    ax2.text(x, 3.55, rs, ha='center', fontsize=7.6, color='#2d6a2d', fontweight='bold')
ax2.add_patch(plt.Circle((9.05, 4.75), 0.30, facecolor='#eeeeee', edgecolor='#999999', lw=0.8))
ax2.text(9.05, 4.75, 'rs10758593', ha='center', va='center', fontsize=5.2, color='#777777')
ax2.text(9.05, 4.15, '片段外', ha='center', fontsize=6.6, color='#999999')
for x, y in [(1.55, 7.25), (5.15, 7.25), (7.65, 7.25)]:
    ax2.plot([x, 5.0], [y, 5.5], color='#33627e', lw=0.8, ls=(0, (3, 2)), alpha=0.75)
ax2.add_patch(plt.Rectangle((0.3, 0.55), 9.4, 1.35, facecolor='#fff6e5', edgecolor='#e0b96a', lw=0.8))
ax2.text(0.6, 1.72, '边界（如实记录）', fontsize=7.6, color='#8a5a00', fontweight='bold', va='top')
ax2.text(0.6, 1.42, 'CDKAL1 全部 8 个 CS 变异均不在胰岛 ATAC 峰 / 活跃 regulome 元件 / 指派增强子内\n（最近者 rs9350271 距 Active_enhancers_II 元件 1,006 bp）——与 Roadmap E087 判定存在跨数据集差异',
         fontsize=6.6, color='#8a5a00', va='top', linespacing=1.45)

# ---------- 中部左栏: 跨祖先 meta 总体检验 ----------
fig.text(0.070, 0.525,
         '跨祖先 meta 总体检验（GCST90861010, MR-MEGA, n=906,568；\n'
         '10/11 lead 可检出，rs2233580 缺失——如实记录）：\n'
         '6/10 达全基因组显著：\n'
         '  rs10466351  P = 3.02e-274\n'
         '  rs2882298   P = 1.93e-41\n'
         '  rs35859536  P = 9.31e-23\n'
         '  rs9348441   P = 4.86e-45\n'
         '  rs6113722   P = 2.40e-11\n'
         '  rs10758593  P = 1.27e-13\n'
         '其余 4/10 名义显著（P = 0.031-0.043）。\n'
         '\n'
         '口径边界：全文件逐祖先列（beta_0..3）未标注祖先标签\n'
         '且小祖先估计发散（如 rs10758593 beta_2 = -20.2），\n'
         '方向判定仅采用正式发表版 SD4 已标注祖先行。',
         fontsize=7.6, color='#555555', linespacing=1.5, va='top')
# 边框
fig.add_artist(plt.Rectangle((0.055, 0.235), 0.26, 0.315, facecolor='#f7f9fa', edgecolor='#bbbbbb', lw=0.8,
               transform=fig.transFigure, zorder=0))

# ---------- Panel C: rs9348441 五祖先验证森林图 ----------
ax3 = fig.add_axes([0.400, 0.225, 0.555, 0.235])
ancs = [('SAS', 0.1163, 0.0303, 1.23e-4), ('AFR', 0.1620, 0.1770, 0.3601), ('HIS', 0.4796, 0.1334, 3.238e-4),
        ('EUR', 0.1014, 0.0098, 5.422e-25), ('EAS', 0.2720, 0.0301, 1.753e-19)]
ys = list(range(len(ancs)))[::-1]
ax3.axvline(0, color='#888888', lw=0.9, ls='--', zorder=2)
for (anc, b, se, p), y in zip(ancs, ys):
    c = '#c0392b' if anc == 'EUR' else ('#e67e22' if anc == 'EAS' else '#2980b9')
    ax3.errorbar(b, y, xerr=1.96*se, fmt='o', color=c, ecolor=c, elinewidth=1.4, capsize=3, ms=6, zorder=4)
    ax3.text(1.28, y, f'β={b:+.4f}, P={p:.3g}', va='center', fontsize=7.6, color=C_TXT)
    ax3.text(-0.60, y, anc, va='center', ha='right', fontsize=8.4, color=C_TXT, fontweight='bold')
ax3.set_yticks([])
ax3.set_xlim(-0.64, 2.12)
ax3.set_ylim(-0.6, len(ancs) - 0.2)
ax3.set_xlabel('对齐至发现效应等位 A 的 CDKAL1 rs9348441 效应（log-OR，GDM）', fontsize=8.8)
ax3.set_title('C  五祖先方向一致验证（Brito Nunes et al. Nat Commun 2026，SD4 标注祖先行）',
              fontsize=10, color=C_TXT, loc='left')
for sp in ('top', 'right', 'left'):
    ax3.spines[sp].set_visible(False)
fig.text(0.400, 0.145,
         '总 meta 关联 P = 4.86e-45；祖先间量级异质性 P = 2.80e-7；五祖先方向全部一致。'
         'EUR/EAS 与 GenDiP 分层汇总数值相同（非独立），SAS/AFR/HIS 为新增祖先证据。',
         fontsize=7.4, color='#666666', va='top')

out = '/workspace/思路BI_CS多组学注释整合_五祖先验证与3D枢纽.png'
fig.savefig(out, dpi=200, facecolor='white')
print('saved', out)
