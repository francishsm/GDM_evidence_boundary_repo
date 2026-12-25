#!/usr/bin/env python3
"""R27b: GLIS3 区域信号标记分析 - 每性状显著信号与 rs10758593 的 LD 及方向关系."""
import csv, json, math

R27 = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r27'
LEAD = 'rs10758593'

# --- LD panel (EAS 1000G CHB+CHS) ---
ld = {}
with open('/tmp/r23/ld_chr9_eas.tsv') as f:
    for ln in f:
        p = ln.split('\t')
        if len(p) < 4: continue
        pos = int(p[1])
        a1, a2 = p[2], p[3]
        doses = [float(x) for x in p[4].strip().split(',')]
        maf = (sum(doses) / (2 * len(doses)))
        maf = min(maf, 1 - maf)
        if maf < 0.01: continue
        ld[pos] = {'a1': a1.upper(), 'a2': a2.upper(), 'maf': maf,
                   'sum': sum(doses), 'sum2': sum(d * d for d in doses), 'n': len(doses)}
print('LD panel usable SNPs:', len(ld))

def r2_from_doses(s1, s2):
    """由两个位点的等位编码计算 r^2 (方向吸收进符号)."""
    n = s1['n']
    v1 = s1['sum2'] / n - (s1['sum'] / n) ** 2
    v2 = s2['sum2'] / n - (s2['sum'] / n) ** 2
    if v1 <= 0 or v2 <= 0: return 0.0, 0.0
    # 协方差不可直接得 -> 用逐样本乘积需要原始剂量; 重扫面板收集配对样本
    return None, None

# 重构: 重扫一次保存原始剂量
doses = {}
with open('/tmp/r23/ld_chr9_eas.tsv') as f:
    for ln in f:
        p = ln.split('\t')
        if len(p) < 4: continue
        pos = int(p[1])
        if pos not in ld: continue
        d = [float(x) for x in p[4].strip().split(',')]
        if sum(1 for x in d if x != x) > 0: continue
        doses[pos] = d

import numpy as np
def r2(p1, p2):
    a, b = np.array(doses[p1]), np.array(doses[p2])
    ok = (a == a) & (b == b)
    a, b = a[ok], b[ok]
    if len(a) < 100: return 0.0
    a = a - a.mean(); b = b - b.mean()
    d = math.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) ** 2

# rs10758593 在 LD 面板中的 pos
lead_pos = 4292083
print('lead in LD panel:', lead_pos in doses)

# --- 每性状信号扫描 ---
TRAITS = ['FG', '1hG', '2hG', 'HbA1c']
out = {}
for lab in TRAITS:
    sigs = []
    with open(f'{R27}/glis3_region_{lab}.tsv') as f:
        rd = csv.DictReader(f, delimiter='\t')
        rows = list(rd)
    for r in rows:
        try:
            p = float(r['p_value'])
        except ValueError:
            continue
        if p < 1e-6:
            sigs.append({'rs': r['rs_id'], 'pos': int(r['base_pair_location']),
                         'p': p, 'EA': r['effect_allele'], 'OA': r['other_allele'],
                         'EAF': r['effect_allele_frequency'],
                         'b0': r['beta_0'], 'b1': r['beta_1'], 'se0': r['se_0'], 'se1': r['se_1']})
    sigs.sort(key=lambda x: x['p'])
    tagged, indep = [], []
    for s in sigs:
        if s['pos'] in doses and lead_pos in doses:
            rr = r2(s['pos'], lead_pos)
            s['r2_lead'] = round(rr, 3)
        else:
            s['r2_lead'] = None
        (tagged if (s['r2_lead'] is not None and s['r2_lead'] >= 0.5) else indep).append(s)
    out[lab] = {'n_sigs': len(sigs), 'lead_tagged': tagged, 'r2_lt_0.5': indep,
                'lead_in_sigs': LEAD in [s['rs'] for s in sigs]}
    print(f"{lab}: {len(sigs)} sigs P<1e-6; lead rs10758593 in sigs: {out[lab]['lead_in_sigs']}; "
          f"tagged(r2>=0.5): {len(tagged)}; r2<0.5: {len(indep)}")
    for s in sigs[:8]:
        print(f"   {s['rs']} pos={s['pos']} P={s['p']:.3g} r2_lead={s['r2_lead']} b0={s['b0'][:7]} b1={s['b1'][:7]}")

json.dump(out, open('/workspace/GDM_evidence_boundary_repo/results/R27_glis3_signal_tagging.json', 'w'), indent=1)
print('saved')
