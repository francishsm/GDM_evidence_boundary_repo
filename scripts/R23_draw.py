#!/usr/bin/env python3
"""R23 figure: regional fine-mapping cross-trait evidence for CDKAL1 and GLIS3.
Panel per gene: Gu GDM -log10p track and EGG placental-weight -log10p track vs
position, with Gu 95% credible-set SNPs highlighted; bottom bars: CS enrichment
medians with Mann-Whitney P."""
import csv, json
import matplotlib
matplotlib.use('Agg')
from matplotlib import font_manager as fm
for _f in ('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc',
           '/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc'):
    try:
        fm.fontManager.addfont(_f)
    except Exception as e:
        print('font warn', e)
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams['font.sans-serif'] = ['Noto Sans CJK JP', 'Noto Sans CJK SC', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

C_GU, C_PW, C_CS, C_TXT = '#c0392b', '#2c6fbb', '#27ae60', '#333333'

JOBS = [
    dict(gene='CDKAL1', tsv='/tmp/r22/rs9348441_fetal.tsv', posmap='/tmp/r23/posmap_rs9348441_fetal.json',
         lead='rs9348441', cs_lead='rs9368222', cs=['rs9368222','rs7766070','rs9348441','rs4710941','rs67131976','rs9350271','rs35261542','rs10440833'],
         med_cs=3.89, med_bg=0.65, mw='P=5.96e-06', pwtag='胎儿基因型 胎盘重量'),
    dict(gene='GLIS3', tsv='/tmp/r22/rs10758593_maternal.tsv', posmap='/tmp/r23/posmap_rs10758593_maternal.json',
         lead='rs10758593', cs_lead='rs10758593', cs=['rs10758593','rs10116772','rs4237150','rs6476839'],
         med_cs=2.36, med_bg=0.35, mw='P=7.0e-04', pwtag='母体基因型 胎盘重量'),
]

fig, axes = plt.subplots(2, 2, figsize=(12.5, 7.4), sharex=False,
                         gridspec_kw=dict(height_ratios=[1, 1], hspace=0.42, wspace=0.22))
out = {}
for col, job in enumerate(JOBS):
    pm = json.load(open(job['posmap']))
    rows = []
    with open(job['tsv']) as f:
        rd = csv.DictReader(f, delimiter='\t')
        for r in rd:
            pos = pm.get(r['rsid'], [None])[0]
            if pos is None:
                continue
            rows.append((pos, -np.log10(max(float(r['gu_p']), 1e-300)),
                         -np.log10(max(float(r['ma_p']), 1e-300)), r['rsid']))
    rows.sort()
    x = np.array([r[0] for r in rows]) / 1e6
    gu = np.array([r[1] for r in rows])
    pw = np.array([r[2] for r in rows])
    lead_pos = pm[job['lead']][0] / 1e6
    cs_pos = [pm[rs][0] / 1e6 for rs in job['cs'] if rs in pm]
    cs_lo, cs_hi = min(cs_pos), max(cs_pos)
    lead_g = pm[job['cs_lead']][0] / 1e6

    for row, (y, colr, lbl) in enumerate([(gu, C_GU, 'Gu2025 GDM（发现，中国）'),
                                          (pw, C_PW, f'EGG {job["pwtag"]}（欧洲）')]):
        ax = axes[row, col]
        ax.axvspan(cs_lo, cs_hi, color=C_CS, alpha=0.14, zorder=0)
        ax.scatter(x, y, s=5, c=colr, alpha=0.55, lw=0)
        ax.axvline(lead_pos, color='#888', ls=':', lw=0.9)
        ax.text(lead_pos, ax.get_ylim()[1]*0.92, ' 发现lead', fontsize=7.5, color='#555', va='top')
        ax.set_ylabel('-log10(P)', fontsize=9)
        ax.set_title(f'{"A" if col==0 else "B"}{row+1}  {job["gene"]}：{lbl}', fontsize=9.5,
                     fontweight='bold', loc='left')
        if row == 0:
            ax.text(0.985, 0.97, f'绿带 = 95% CS（{len(job["cs"])} SNP）', transform=ax.transAxes,
                    fontsize=8, color=C_CS, ha='right', va='top',
                    bbox=dict(fc='white', ec=C_CS, lw=0.6, alpha=0.9))
        if row == 1:
            ax.set_xlabel('chr 坐标（GRCh37，Mb）', fontsize=9)
    out[job['gene']] = dict(n=len(rows), cs_lo=cs_lo, cs_hi=cs_hi)

# bottom text panel
fig.text(0.5, 0.055,
         'C. 精细定位 credible set 内变异的跨表型证据富集（EAS 参考LD；绿带=95% CS）：'
         'CDKAL1 胎儿 -log10P 中位数 3.89 vs 区域背景 0.65（Mann-Whitney P=5.96e-06）；'
         'GLIS3 母体 2.36 vs 0.35（P=7.0e-04）。\n'
         'LD 敏感性：改用错配 EUR 参考LD时发现统计精细定位退化为单 SNP CS（PIP=1、IBSS 不收敛），'
         '支持祖先匹配 LD 的必要性。描述性、假设生成，非独立复制。',
         ha='center', fontsize=8.6, color=C_TXT)
fig.subplots_adjust(bottom=0.17, top=0.94)
fp = '/workspace/思路BF_精细定位CS跨表型证据富集.png'
fig.savefig(fp, dpi=150)
print('saved', fp)
