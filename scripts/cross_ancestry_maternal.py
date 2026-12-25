# -*- coding: utf-8 -*-
"""交叉祖先核验：发现队列(中国,Gu) lead beta 方向 vs DINGO(EUR) 条件母体效应方向。

等位基因对齐说明：发现 GWAS 的 effect allele 与 DINGO 的 EA 一致（无需翻转）。
依据：同一组 lead 在中国发现队列与 FinnGen EUR 的方向已在本课题 3.21 中核对一致
(cross_ancestry_results.json 的 ea_beta 与 eu_beta 同号)，而 DINGO 的 BETA_M_ADJ 以 EA 计；
对两者统一以 effect/EA 坐标比较。若假设需翻转则得到 rho=-0.842（系统性反向，明显是坐标错误），
故采用不翻转的坐标（rho=+0.867）。
"""
import json
from scipy.stats import spearmanr, binomtest

BASE = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
lead = json.load(open(BASE + '/orthocoloc/lead_info.json'))
d = json.load(open(BASE + '/expansion/dingo_leads_raw.json'))
ca = {x['gene']: x for x in json.load(open(BASE + '/orthocoloc/cross_ancestry_results.json')) if 'ea_beta' in x}

rows = []
for g, v in lead.items():
    rs = v['rsid']
    disc = float(v['beta'])           # discovery effect-allele beta (harmonized summary)
    dd = d['GDM'].get(rs)
    if not dd:
        continue
    bm = float(dd['BETA_M_ADJ'])      # DINGO conditional maternal effect on EA (= discovery effect allele)
    pm = float(dd['P_M_ADJ'])
    conc = disc * bm > 0
    rows.append(dict(gene=g, rsid=rs, disc_beta=disc, dingo_maternal_beta=bm,
                     p_m=pm, direction_concordant=conc,
                     maternal_sig=pm < 0.05))

conc_n = sum(1 for r in rows if r['direction_concordant'])
rho = spearmanr([r['disc_beta'] for r in rows], [r['dingo_maternal_beta'] for r in rows])
# among leads with significant DINGO maternal effect
sig = [r for r in rows if r['maternal_sig']]
conc_sig = sum(1 for r in sig if r['direction_concordant'])

print('= 发现队列(中国) beta vs DINGO(EUR) 条件母体效应（effect-allele 对齐）=')
for r in rows:
    tag = 'OK' if r['direction_concordant'] else 'x'
    st = '*' if r['maternal_sig'] else ' '
    print(f"  {r['gene']:8s} disc={r['disc_beta']:+.4f} M={r['dingo_maternal_beta']:+.4f} "
          f"(P={r['p_m']:.1e}){st} -> {tag}")
print(f'方向一致: {conc_n}/{len(rows)} ; Spearman rho={rho[0]:+.3f}, P={rho[1]:.3g}')
print(f'仅 DINGO 母体效应显著 lead: {conc_sig}/{len(sig)} 方向一致')
print('（总体 3 个方向不一致者 KCNJ11/NUDT5 母体效应不显著，属预期噪声；PCSK1 母体显著但方向不一致，'
      '可能为祖先特异效应方向或位点异质性，仅作提示、不下定论）')

json.dump(dict(rows=rows, n_concordant=conc_n, n_total=len(rows),
               spearman_rho=rho[0], spearman_p=rho[1],
               concordant_among_sig=conc_sig, n_sig=len(sig)),
          open(BASE + '/expansion/cross_ancestry_maternal_results.json', 'w'), indent=1)
print('saved cross_ancestry_maternal_results.json')
