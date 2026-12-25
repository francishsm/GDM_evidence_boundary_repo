# -*- coding: utf-8 -*-
"""思路E：1hG 母体效应跨表型相关偏弱——真正不同的架构，还是低效能/噪声？
DINGO EUR 母体样本量：GDM 766,250(29,640例)、FG 17,810、1hG 7,736、2hG 10,784。
1hG 样本最小。检验：若 1hG 的较低相关可由较大 SE / 较低信噪比解释，
则不应宣称"1hG 架构独立"，而应归为效能限制（更严谨）。
"""
import json, itertools, math
from scipy.stats import spearmanr

BASE = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
cp = json.load(open(BASE + '/expansion/cross_phenotype_mf_results.json'))
recs = cp['records']
N = {'GDM': 766250, 'FG': 17810, '1hG': 7736, '2hG': 10784}
PH = ['GDM', 'FG', '1hG', '2hG']
RS = list(cp['matrix'].keys())

print('=== 各表型母体条件效应的信噪指标（10 leads）===')
stats = {}
for ph in PH:
    sub = [r for r in recs if r['phen'] == ph]
    ses = [r['se_m'] for r in sub]
    zs = [abs(r['z_m']) for r in sub]
    z2 = sum(z*z for z in zs)/len(zs)
    # 简化信噪：E[z^2] = 1 + SNR^2（零假设下 E[z^2]=1）
    snr2 = max(z2 - 1, 0)
    nsig = sum(1 for r in sub if r['p_m'] < 0.05)
    stats[ph] = dict(N=N[ph], mean_se=sum(ses)/len(ses), mean_z2=z2,
                     snr=math.sqrt(snr2), n_sig=nsig)
    print(f'  {ph:4s} N={N[ph]:>7d}  meanSE={stats[ph]["mean_se"]:.4f}  '
          f'mean z^2={z2:.2f}  SNR≈{stats[ph]["snr"]:.2f}  |z|>1.96等效显著={nsig}/10')

print('\n=== 6 对跨表型 rho 与"信噪预期"对照 ===')
pairs = list(itertools.combinations(PH, 2))
rows = []
for a, b in pairs:
    za = [next(r['z_m'] for r in recs if r['rsid']==rs and r['phen']==a) for rs in RS]
    zb = [next(r['z_m'] for r in recs if r['rsid']==rs and r['phen']==b) for rs in RS]
    rho, p = spearmanr(za, zb)
    # 预期相关 ∝ sqrt(SNR_a * SNR_b)（共享架构、噪声独立的简化模型）
    expect = math.sqrt(stats[a]['snr'] * stats[b]['snr'])
    rows.append((f'{a}-{b}', rho, p, expect))
    print(f'  {a:4s}-{b:4s}  observed rho={rho:+.3f} (P={p:.3g})  sqrt(SNR_a*SNR_b)={expect:.2f}')

obs = [r[1] for r in rows]
exp = [r[3] for r in rows]
rr = spearmanr(obs, exp)
print(f'\n观测 rho 与信噪预期的 Spearman 一致度: rho={rr[0]:+.3f}, P={rr[1]:.3g}')

# 剔除法：1hG 相关低是否因 1hG 的 z 噪声大？比较含/不含 1hG 的 rho 均值
rho_with_1h = [r[1] for r in rows if '1hG' in r[0]]
rho_no_1h = [r[1] for r in rows if '1hG' not in r[0]]
print(f'含 1hG 的 rho 均值={sum(rho_with_1h)/len(rho_with_1h):+.3f}；'
      f'不含 1hG 的 rho 均值={sum(rho_no_1h)/len(rho_no_1h):+.3f}')

json.dump(dict(stats=stats,
               pairs=[dict(pair=r[0], rho=r[1], p=r[2], expect=r[3]) for r in rows],
               obs_exp_rho=rr[0], obs_exp_p=rr[1],
               mean_rho_with_1h=sum(rho_with_1h)/len(rho_with_1h),
               mean_rho_no_1h=sum(rho_no_1h)/len(rho_no_1h)),
          open(BASE + '/expansion/onehg_power_results.json','w'), indent=1)
print('\nsaved onehg_power_results.json')
