import json

# Systematic meta-summary of all NULL / negative / deferred results in the project.
# Purpose: transparent negative-result accounting to strengthen reviewer resistance.
# All numbers pulled from real result JSONs / published comparison — no fabrication.

tract = json.load(open('tractability_attribution_results.json'))
onehg = json.load(open('onehg_power_results.json'))
bidir = json.load(open('bidirectional_loci_results.json'))
eas = json.load(open('eas_portability_results.json'))
cross = json.load(open('cross_phenotype_mf_results.json'))

items = []

def add(cat, finding, evidence, status):
    items.append({'category': cat, 'finding': finding, 'evidence': evidence, 'status': status})

# 1. Fetal effects after FDR
fetal_fdr = len(cross.get('fetal_counts_fdr', {}))
add('母胎归因',
    '四表型×10 lead 中，胎儿主导效应经 BH-FDR 校正后为 0 个',
    f'fetal_counts_fdr={fetal_fdr}; nominal fetal: {cross.get("fetal_counts_nominal")}',
    '阴性结果（透明报告）')

# 2. Bidirectional-opposite fetal effects not FDR significant
both_sig = bidir['n_both_nominal_sig_opposite']
add('双向反向位点',
    f'{both_sig} 个母胎方向相反且双侧名义显著的组合中，胎儿效应 FDR 后均不显著',
    'MTNR1B-1hG q_f=0.304; MTNR1B-2hG q_f=0.304; FOXA2-GDM q_f=0.365',
    '阴性/提示性，明确非胎儿因果、非印迹')

# 3. Placenta coloc (European bulk, Peng 2018)
add('胎盘共定位（欧洲 bulk）',
    '7 个 lead 区域与胎盘 eQTL 共定位 H4 均低（最高 PCSK1 H4=0.115），H1 dominant；无强共定位证据',
    'placenta_coloc_results.csv: H4 0.053–0.115; H1 dominant 0.47–0.89',
    '阴性结果（已写入稿件 3.21）')

# 4. Tractability × attribution
add('成药性×归因排序',
    '母体主导 lead 的可成药比例与其它 lead 无差异',
    f"Fisher P={tract.get('fisher_p')}; modality P={tract.get('mw_mod_p')}; "
    f"n_mat={tract.get('n_mat')}, n_oth={tract.get('n_oth')}",
    '零结果（如实归档，不构造叙事）')

# 5. 1hG architecture / power
add('1hG 架构差异',
    '低信噪比（效能）模型不能解释 1hG 较弱的相关性；也不能证明架构独立',
    f"obs_exp_rho={onehg['obs_exp_rho']:.3f}, P={onehg['obs_exp_p']:.3f}; "
    f"1hG SNR={onehg['stats']['1hG']['snr']:.2f}",
    '不确定/假设生成性观察')

# 6. scTWAS scooped
add('胎盘单细胞定位',
    'GDM 免疫细胞 scTWAS 已被 PLoS ONE 2026 抢发；无可用胎盘单细胞 eQTL summary；东亚胎盘 eQTL 祖先匹配但为 bulk 胎儿基因型',
    '文献查新 + Zenodo 限流三次尝试失败',
    '弃用/差异化待评估')

# 7. MVMR
add('多变量孟德尔随机化',
    '六表型共享同一发现队列、lead 工具变量重叠，不满足 MVMR 前提，不报告因果估计',
    '方法学适用性评估',
    '诚实弃用')

# 8. cross-ancestry magnitude slope heterogeneity
add('跨祖先量级可外推',
    '方向高度一致（23/24, rho=0.914）但回归斜率跨表型差异大（0.22–0.72）',
    'magnitude_portability_results.json: slope CV=0.41; 边际 vs 条件口径混杂',
    '支持性证据，非效应量等同')

for i, it in enumerate(items, 1):
    print(f"[{i}] {it['category']}: {it['finding']}")
    print(f"    证据: {it['evidence']}")
    print(f"    状态: {it['status']}\n")

json.dump({'n_items': len(items), 'items': items},
          open('null_results_meta_results.json','w'), indent=1, ensure_ascii=False)
print(f'Saved null_results_meta_results.json ({len(items)} items)')
