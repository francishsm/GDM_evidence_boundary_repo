# -*- coding: utf-8 -*-
"""思路B：条件母体效应能否外推到东亚？
EAS 逐祖先边际母体效应（GDM/FG/2hG，8 leads） vs DINGO EUR 条件母体效应。
等位基因核对：EAS a1（effect allele）与 DINGO EA 全部一致（转大写逐一核对），无需翻转。
严谨边界：EAS 为边际母体效应（无 DINGO 条件效应），EUR 为条件母体效应；
跨祖先 + 边际/条件混合，方向一致是支持性证据，非严格复制。
"""
import json
from scipy.stats import spearmanr, binomtest

BASE = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
eas = json.load(open(BASE + '/orthocoloc/gendip_indep_eas_traits_leads.json'))
dingo = json.load(open(BASE + '/expansion/dingo_leads_raw.json'))
lead = json.load(open(BASE + '/orthocoloc/lead_info.json'))
rs2g = {v['rsid']: g for g, v in lead.items()}

MAP = {'EastAsian_GDM_maternal': 'GDM',
       'EastAsian_FastingGlucose_maternal': 'FG',
       'EastAsian_2hGlucose_maternal': '2hG'}

rows = []
allele_check = []
for etrait, ph in MAP.items():
    for rs, v in eas[etrait].items():
        dd = dingo.get(ph, {}).get(rs)
        if not dd:
            continue
        ea_eas = v['a1'].upper()
        ea_dingo = dd['EA'].upper()
        # 核对：EAS effect allele == DINGO EA?
        same = ea_eas == ea_dingo
        allele_check.append((ph, rs, ea_eas, ea_dingo, same))
        be = float(v['beta'])          # on EAS effect allele = DINGO EA (verified same)
        bm = float(dd['BETA_M_ADJ'])   # conditional maternal on DINGO EA
        pm = float(dd['P_M_ADJ'])
        rows.append(dict(gene=rs2g.get(rs, '?'), rsid=rs, phen=ph,
                         eas_beta=be, eas_p=float(v['p']), eas_N=int(v['N']),
                         dingo_maternal_beta=bm, dingo_p_m=pm,
                         direction_concordant=be * bm > 0,
                         dingo_maternal_sig=pm < 0.05))

print('=== 等位基因核对（EAS a1 vs DINGO EA）===')
n_same = sum(1 for *_, s in allele_check if s)
print(f'一致 {n_same}/{len(allele_check)}')
for ph, rs, a, b, s in allele_check:
    if not s:
        print(f'  MISMATCH {ph} {rs}: EAS a1={a} DINGO EA={b}')
print('（全部一致 => EAS beta 与 DINGO 条件母体 beta 在同一 effect-allele 坐标，可直接比方向）')

print('\n=== 跨祖先 × 跨表型母体效应方向对照 ===')
for ph in ['GDM', 'FG', '2hG']:
    sub = [r for r in rows if r['phen'] == ph]
    conc = sum(1 for r in sub if r['direction_concordant'])
    rho = spearmanr([r['eas_beta'] for r in sub], [r['dingo_maternal_beta'] for r in sub])
    print(f'-- {ph}: 方向一致 {conc}/{len(sub)} ; Spearman rho={rho[0]:+.3f} (P={rho[1]:.3g})')
    for r in sub:
        tag = 'OK' if r['direction_concordant'] else 'x'
        st = '*' if r['dingo_maternal_sig'] else ' '
        print(f"   {r['gene']:8s} EAS={r['eas_beta']:+.4f}(P={r['eas_p']:.1e})  "
              f"M_EUR={r['dingo_maternal_beta']:+.4f}(P={r['dingo_p_m']:.1e}){st} -> {tag}")

all_conc = sum(1 for r in rows if r['direction_concordant'])
rho_all = spearmanr([r['eas_beta'] for r in rows], [r['dingo_maternal_beta'] for r in rows])
print(f'\n=== 合并（3 表型 × 8 lead = {len(rows)} 组合）===')
print(f'方向一致 {all_conc}/{len(rows)} ; 二项检验 P={binomtest(all_conc, len(rows), 0.5).pvalue:.3g}')
print(f'Spearman rho={rho_all[0]:+.3f}, P={rho_all[1]:.3g}')
# 仅 DINGO 母体显著组合
sig = [r for r in rows if r['dingo_maternal_sig']]
print(f'仅 EUR 母体显著组合: {sum(1 for r in sig if r["direction_concordant"])}/{len(sig)} 方向一致')

json.dump(dict(rows=rows,
               allele_check_ok=n_same, allele_check_total=len(allele_check),
               n_concordant=all_conc, n_total=len(rows),
               rho_all=rho_all[0], rho_all_p=rho_all[1],
               concordant_among_sig=sum(1 for r in sig if r['direction_concordant']),
               n_sig=len(sig)),
          open(BASE + '/expansion/eas_portability_results.json', 'w'), indent=1)
print('\nsaved eas_portability_results.json')
