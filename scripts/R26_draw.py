# -*- coding: utf-8 -*-
"""R26 draw: 四性状 PheWAS 方向一致性热图 (思路BJ图).
Panel A: lead x trait 显著性 (-log10 P, 灰=缺失/不可解析)
Panel B: lead x trait 方向一致性 (n_concordant/n_stable, 灰=缺失)
Panel C: 歧义变异 EAF 仲裁示意"""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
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
S = json.load(open('/workspace/GDM_evidence_boundary_repo/results/R26_glycemic_phewas_summary.json'))
traits = ['FG', '1hG', '2hG', 'HbA1c']
leads = ['rs10758593', 'rs2233580', 'rs35859536', 'rs4148646', 'rs10466351',
         'rs10487796', 'rs9348441', 'rs2882298', 'rs6113722', 'rs10795945', 'rs149336329']
T = S['traits']

def cell(rs, tr):
    e = T.get(tr, {}).get(rs, {})
    if e.get('status'):
        return None
    return e

# ---- Panel A: -log10 P ----
P = np.full((len(leads), len(traits)), np.nan)
for j, tr in enumerate(traits):
    for i, rs in enumerate(leads):
        e = cell(rs, tr)
        if e and e.get('p_assoc'):
            P[i, j] = min(-np.log10(e['p_assoc']), 20)

# ---- Panel B: concordant/stable ----
C = np.full((len(leads), len(traits)), np.nan)
for j, tr in enumerate(traits):
    for i, rs in enumerate(leads):
        e = cell(rs, tr)
        if e and e.get('n_stable_anc'):
            C[i, j] = e['n_concordant'] / e['n_stable_anc']

fig = plt.figure(figsize=(12.6, 10.6))
fig.suptitle('妊娠血糖四性状 lead 级 PheWAS（GCST90861011-14, 同一研究家族内表型分解）',
             fontsize=15, fontweight='bold', y=0.975, color=C_TXT)

# Panel A
ax1 = fig.add_axes([0.30, 0.60, 0.62, 0.30])
masked = np.ma.masked_invalid(P)
cmap = plt.get_cmap('YlOrRd').copy()
cmap.set_bad('#e8e8e8')
im1 = ax1.imshow(masked, aspect='auto', cmap=cmap, vmin=0, vmax=20)
ax1.set_xticks(range(len(traits))); ax1.set_xticklabels(['空腹血糖 FG', '1h 血糖', '2h 血糖', 'HbA1c'], fontsize=11)
ax1.set_yticks(range(len(leads))); ax1.set_yticklabels(leads, fontsize=10)
for i in range(len(leads)):
    for j in range(len(traits)):
        v = P[i, j]
        if not np.isnan(v):
            p = cell(leads[i], traits[j])['p_assoc']
            star = '**' if p < 5e-8 else ('*' if p < 5e-6 else '')
            ax1.text(j, i, f'{v:.1f}{star}' if star else f'{v:.1f}', ha='center', va='center',
                     fontsize=9, color='white' if v > 11 else C_TXT)
        else:
            ax1.text(j, i, 'n/a', ha='center', va='center', fontsize=8, color='#999999')
ax1.set_title('A  关联显著性 -log10(P)（** P<5e-8, * P<5e-6; 灰=该性状文件缺失）', fontsize=12, color=C_TXT, pad=10)
cb1 = fig.colorbar(im1, ax=ax1, fraction=0.035, pad=0.015); cb1.set_label('-log10(P)', fontsize=10)
ax1.set_xticks(np.arange(-.5, 4, 1), minor=True); ax1.set_yticks(np.arange(-.5, 11, 1), minor=True)
ax1.grid(which='minor', color='white', linewidth=1.6)

# Panel B
ax2 = fig.add_axes([0.30, 0.22, 0.62, 0.30])
cmap2 = plt.get_cmap('RdYlGn').copy()
cmap2.set_bad('#e8e8e8')
im2 = ax2.imshow(np.ma.masked_invalid(C), aspect='auto', cmap=cmap2, vmin=0, vmax=1)
ax2.set_xticks(range(len(traits))); ax2.set_xticklabels(['空腹血糖 FG', '1h 血糖', '2h 血糖', 'HbA1c'], fontsize=11)
ax2.set_yticks(range(len(leads))); ax2.set_yticklabels(leads, fontsize=10)
for i in range(len(leads)):
    for j in range(len(traits)):
        e = cell(leads[i], traits[j])
        v = C[i, j]
        if not np.isnan(v):
            dark = v > 0.7
            ax2.text(j, i, f'{e["n_concordant"]}/{e["n_stable_anc"]}', ha='center', va='center',
                     fontsize=9, color='white' if dark else C_TXT,
                     fontweight='bold' if dark else 'normal')
        else:
            ax2.text(j, i, 'n/a', ha='center', va='center', fontsize=8, color='#999999')
ax2.set_title('B  方向一致性（GDM 效应等位 升高血糖性状 = 一致；大祖先层计数）', fontsize=12, color=C_TXT, pad=10)
cb2 = fig.colorbar(im2, ax=ax2, fraction=0.035, pad=0.015); cb2.set_label('一致比例', fontsize=10)
ax2.set_xticks(np.arange(-.5, 4, 1), minor=True); ax2.set_yticks(np.arange(-.5, 11, 1), minor=True)
ax2.grid(which='minor', color='white', linewidth=1.6)

# 底注
fig.text(0.045, 0.085,
         '数据: Brito Nunes et al. Nat Commun 2026 四性状多祖先 meta (GCST90861011-14, md5 校验); MR-MEGA 沉淀文件总体 beta 列为 #NA,\n'
         '逐祖先列 beta_0..3 无标签且小祖先发散 (|beta|>1 标记为不稳定并剔除); 方向判定仅用两大祖先层。\n'
         '等位对齐: 链补齐映射 + 三个回文变异 (rs4148646 C/G, rs10487796 A/T, rs9348441 A/T) 用 EAF 最近匹配仲裁链向\n'
         '(其中两个的朴素链向读法被反转); rs2233580 四文件缺失; HbA1c n=7-10k 功效有限。\n'
         '解读: 多数 lead 效应等位升高妊娠血糖 (经典血糖通道, 如 MTNR1B/PCSK1/CDKAL1 FG); GLIS3 rs10758593 为 2hG 一致 (3/3)\n'
         '而 FG/1hG 反向/混合 - 妊娠时相特异模式, 支持其作为边界条件而非经典血糖通道位点。',
         fontsize=9.5, color=C_TXT, va='top', linespacing=1.45)

fig.savefig('/workspace/思路BJ_妊娠血糖四性状PheWAS方向一致性.png', dpi=170, facecolor='white')
print('saved BJ')
