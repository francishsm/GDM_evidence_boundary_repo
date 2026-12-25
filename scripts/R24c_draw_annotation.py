# -*- coding: utf-8 -*-
"""R24c v2: CS 变异胰岛(E087)/全胰腺(E098)染色质状态对比图 — EID 已双重核实."""
import json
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
STATE_COLORS = {
    '1_TssA': '#e41a1c', '2_TssAFlnk': '#ff7f00', '5_TxWk': '#377eb8',
    '7_Enh': '#4daf4a', '15_Quies': '#f0f0f0',
}
STATE_SHORT = {'1_TssA': '1_TssA\n启动子', '2_TssAFlnk': '2_TssAFlnk\nTSS侧翼', '5_TxWk': '5_TxWk\n转录弱',
               '7_Enh': '7_Enh\n增强子', '15_Quies': '15_Quies\n静默'}

d = json.load(open('/workspace/GDM_evidence_boundary_repo/results/R24_cs_functional_annotation.json'))
st = d['chromatin_states']
pips = {'rs9368222': 0.347, 'rs7766070': 0.329, 'rs9348441': 0.111, 'rs4710941': 0.055,
        'rs67131976': 0.049, 'rs9350271': 0.036, 'rs35261542': 0.032, 'rs10440833': 0.029,
        'rs10758593': 0.415, 'rs10116772': 0.217, 'rs4237150': 0.208, 'rs6476839': 0.152}
cols = ['rs9368222', 'rs7766070', 'rs9348441', 'rs9350271', 'rs4710941', 'rs67131976', 'rs35261542', 'rs10440833',
        'rs10758593', 'rs10116772', 'rs4237150', 'rs6476839']
div = 8

fig = plt.figure(figsize=(12.0, 5.2))

ax = fig.add_axes([0.075, 0.30, 0.50, 0.52])
rows = [('E087_islet', 'E087 胰岛\n(Pancreatic Islets)'), ('E098_pancreas', 'E098 全胰腺\n(Pancreas)')]
ax.set_xlim(-1.5, len(cols) - 0.4)
ax.set_ylim(2.3, -1.25)
ax.set_autoscale_on(False)
for ri, (tag, lab) in enumerate(rows):
    y = ri * 1.0
    ax.text(-0.55, y, lab, ha='right', va='center', fontsize=8.8, color=C_TXT, linespacing=1.5)
    for xi, rs in enumerate(cols):
        s = st[rs][tag]
        c = STATE_COLORS.get(s, '#eeeeee')
        ax.add_patch(plt.Rectangle((xi - 0.42, y - 0.35), 0.84, 0.70, facecolor=c,
                                   edgecolor='#555555' if 'Quies' not in s else '#cccccc', lw=0.8))
        ax.text(xi, y, STATE_SHORT.get(s, s), ha='center', va='center', fontsize=6.6,
                color=C_TXT if 'Quies' not in s else '#999999')
ax.text((div - 1) / 2, -0.92, 'CDKAL1 95% CS（8 SNP）', ha='center', fontsize=9,
        color=C_TXT, fontweight='bold')
ax.text(div + 1.5, -0.92, 'GLIS3 95% CS（4 SNP）', ha='center', fontsize=9,
        color=C_TXT, fontweight='bold')
ax.axvline(div - 0.5, color='#aaaaaa', lw=0.8, ls='--')
for xi, rs in enumerate(cols):
    ax.text(xi, -0.40, f'{rs}\nPIP={pips[rs]:.2f}', ha='center', va='bottom', fontsize=6.4,
            color=C_TXT, linespacing=1.3)
ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values():
    sp.set_visible(False)
ax.set_title('A. CS 变异染色质状态（Roadmap 15 核心模型，GRCh37）', fontsize=10.2, color=C_TXT,
             loc='left', pad=30)

# ---- Panel B: counts ----
axB = fig.add_axes([0.735, 0.36, 0.15, 0.44])
cdk_iso = sum(1 for rs in cols[:8] if 'Quies' not in st[rs]['E087_islet'])
cdk_pan = sum(1 for rs in cols[:8] if 'Quies' not in st[rs]['E098_pancreas'])
gl_iso = sum(1 for rs in cols[8:] if 'Quies' not in st[rs]['E087_islet'])
gl_pan = sum(1 for rs in cols[8:] if 'Quies' not in st[rs]['E098_pancreas'])
vals = [cdk_iso / 8 * 100, gl_iso / 4 * 100, cdk_pan / 8 * 100, gl_pan / 4 * 100]
labels = [f'{cdk_iso}/8', f'{gl_iso}/4', f'{cdk_pan}/8', f'{gl_pan}/4']
xb = [0, 1.0, 2.4, 3.4]
axB.bar(xb, vals, color=['#c0392b', '#c0392b', '#377eb8', '#377eb8'], width=0.55)
for i, (v, l) in enumerate(zip(vals, labels)):
    axB.text(xb[i], v + 4, l, ha='center', fontsize=8.5, color=C_TXT)
axB.set_xticks(xb)
axB.set_xticklabels(['胰岛', '胰岛', '全胰腺', '全胰腺'], fontsize=8.5)
axB.text(0.5, 116, 'CDKAL1 CS', fontsize=8.8, color=C_TXT, ha='center', fontweight='bold')
axB.text(2.9, 116, 'GLIS3 CS', fontsize=8.8, color=C_TXT, ha='center', fontweight='bold')
axB.set_ylim(0, 130)
axB.set_ylabel('非静默态变异比例 (%)', fontsize=8.3)
axB.tick_params(axis='y', labelsize=7.5)
for sp in ('top', 'right'):
    axB.spines[sp].set_visible(False)
axB.set_title('B. 活跃态（非 15_Quies）比例', fontsize=9.5, color=C_TXT, loc='left', pad=26)

fig.text(0.06, 0.275,
         'C. 核心发现（EID 已双重核实：E087=胰岛 via ENCODE ENCSR034KRZ 别名 roadmap-epigenomics:E087；E098=全胰腺 via ENCSR005DUS）：'
         'CDKAL1 95% CS 的 8 个变异在\n全胰腺组织 8/8 处于活跃态（5_TxWk 转录/7_Enh 增强子），其中 rs9350271 在胰岛为增强子、rs4710941 为弱转录态；'
         'GLIS3 CS 4 个变异在胰岛\n全部处于活跃态，且 3/4 命中启动子/TSS 侧翼（1_TssA、2_TssAFlnk）——两基因 CS 变异均落在胰腺相关活跃调控染色质内，'
         'GLIS3 信号在胰岛\n呈现启动子近端特征。GTEx v8（查询成功的 variant ID）：CDKAL1 CS 无任何组织显著 eQTL；GLIS3 CS lead rs10758593 与 rs6476839 '
         '为 GLIS3 甲状腺\neQTL（P<1.5e-05，nes<0），提示部分 GLIS3 信号可能经甲状腺等非胰腺组织外推。描述性注释，假设生成，非因果推断。',
         ha='left', va='top', fontsize=7.8, color=C_TXT, linespacing=1.6)

out = '/workspace/思路BH_精细定位CS胰腺染色质与GTEx注释.png'
fig.savefig(out, dpi=200, facecolor='white')
print('saved', out)
print('CDKAL1 islet active:', cdk_iso, '/8; pancreas active:', cdk_pan, '/8')
print('GLIS3 islet active:', gl_iso, '/4; pancreas active:', gl_pan, '/4')
