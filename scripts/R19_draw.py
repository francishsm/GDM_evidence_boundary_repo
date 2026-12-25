#!/usr/bin/env python3
"""R19: 漏洞修补闭环图（思路BB）- 三个修补项的验证闭环 + N2 状态."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

C = dict(dark='#1a2a3a', gray='#8a9aa8', green='#2e8b57', amber='#d9971e',
         blue='#3a7bc8', red='#c0392b', light='#eef3f7')
plt.rcParams['font.family'] = 'DejaVu Sans'

fig, ax = plt.subplots(figsize=(13.2, 10.2), dpi=200)

items = [
    ("R19-fix-1\nSample-overlap wording",
     "GWAS-by-subtraction discovery &\nreplication stages share the\nFinnGen base sample",
     "Main manuscript checked: already\nstates 'same-source evidence is not\nindependent' - no change needed;\nR18 JSON interpretation downgraded",
     "SOLVED\n'replication' ->\n'stage-consistency'\n(manuscript untouched)",
     C['green']),
    ("R19-fix-2\nComponent-class power",
     "FOXA2 (nom. P=5.0e-5, < GWS)\nand PAX4 (absent from file)\nwere classified as 'not a\ncomponent locus' - over-claim",
     "R18_classification_fixed.json\nupdated: FOXA2/PAX4 ->\nUNDETERMINED (insufficient\npower); counts 2 / 7 / 2; fig BA redrawn",
     "SOLVED\nundetermined =\ninsufficient power,\nNOT exclusion",
     C['green']),
    ("R19-fix-3\nN2 multi-ancestry\n(SAS/AFR/HIS)",
     "GCST90861010 (906 MB)\nmulti-ancestry GDM meta:\nv1 API deprecated (410), no\nharmonised tabix, HTTPS throttled",
     "FTP bucket located;\nmd5-checked ranged download\nrunning (2 MB x 3, backoff);\nstreaming rsID scan script ready",
     "IN PROGRESS\nentry opened; download\nresumable;\nhonest deferral",
     C['amber']),
]

XL, XR = 0.0, 13.0
ax.set_xlim(XL, XR)
ax.set_ylim(0, 13.2)
ax.axis('off')
ax.text(6.5, 12.95, 'R19 vulnerability-repair loop', ha='center', fontsize=14, fontweight='bold', color=C['dark'])
ax.text(6.5, 12.45, 'two repairs closed with verifiable evidence; one deferred with resumable download state',
        ha='center', fontsize=9.5, color=C['gray'])

cols = [(0.15, 2.45), (2.85, 5.75), (6.15, 9.15), (9.55, 12.75)]
H = 2.95
y = 10.55
for name, vuln, action, result, col in items:
    (x1, x2), (x3, x4), (x5, x6), (x7, x8) = cols
    ax.add_patch(plt.Rectangle((x1, y-H), x2-x1, H, fc=C['light'], ec=col, lw=1.5))
    ax.text(x1+0.15, y-0.28, name, fontsize=9.2, fontweight='bold', color=C['dark'], va='top')
    ax.add_patch(plt.Rectangle((x3, y-H), x4-x3, H, fc='white', ec=C['gray'], lw=1.0))
    ax.text(x3+0.15, y-0.28, vuln, fontsize=8.2, color=C['dark'], va='top')
    ax.add_patch(plt.Rectangle((x5, y-H), x6-x5, H, fc='white', ec=C['gray'], lw=1.0))
    ax.text(x5+0.15, y-0.28, action, fontsize=8.2, color=C['dark'], va='top')
    ax.add_patch(plt.Rectangle((x7, y-H), x8-x7, H, fc=col, ec=col, lw=1.2, alpha=0.14))
    ax.text(x7+0.15, y-0.28, result, fontsize=8.2, color=col, va='top', fontweight='bold')
    for x0 in ((x2+x3)/2, (x4+x5)/2, (x6+x7)/2):
        ax.annotate('', xy=(x0+0.22, y-H/2), xytext=(x0-0.06, y-H/2),
                    arrowprops=dict(arrowstyle='->', color=C['dark'], lw=1.4))
    y -= 3.45

ax.text(6.5, 0.28,
        'Manuscript logic chain: the three boundary statements (no independent Chinese replication / H4 prior-sensitive / no causal\n'
        'inference) remain intact. Repairs tighten wording and classification honesty - they do not weaken any published claim.',
        ha='center', fontsize=8.8, color=C['dark'],
        bbox=dict(boxstyle='round', fc=C['light'], ec=C['gray']))

out = '/workspace/思路BB_漏洞修补闭环.png'
plt.savefig(out, bbox_inches='tight', facecolor='white')
print('saved', out)
