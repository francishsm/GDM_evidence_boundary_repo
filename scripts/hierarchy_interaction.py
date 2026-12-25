# -*- coding: utf-8 -*-
"""思路N（降级版）：三表型×两源层级的"表型×祖先交互"严格检验。
核实结论：EAS 独立母体只有 GDM/FG/2hG 三表型（无1hG），且 lead_info(中国发现)
与 EAS 母体大量 effect-allele 翻转、为单表型边际效应，不能当独立第三祖先。
故"四表型×三祖先"不可行，降级为：在已有24组合上检验 eas_z×表型 交互。
"""
import json, numpy as np
import pandas as pd, statsmodels.formula.api as smf
BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
eas=json.load(open(f'{BASE}/expansion/eas_portability_results.json'))
df=pd.DataFrame(eas['rows'])
df['eas_z']=df.groupby('phen')['eas_beta'].transform(lambda s:(s-s.mean())/s.std(ddof=0))
df['eur_z']=df.groupby('phen')['dingo_maternal_beta'].transform(lambda s:(s-s.mean())/s.std(ddof=0))
df['phen']=pd.Categorical(df['phen'],categories=['GDM','FG','2hG'])

m_main=smf.ols('eur_z ~ eas_z + C(phen)',data=df).fit()
m_int =smf.ols('eur_z ~ eas_z * C(phen)',data=df).fit()
from scipy.stats import chi2
lr=2*(m_int.llf-m_main.llf); df_lr=int(m_int.df_model-m_main.df_model); p_lr=chi2.sf(lr,df_lr)

# 每个表型斜率 + 95%CI
per={}
for ph,g in df.groupby('phen',observed=True):
    m=smf.ols('eur_z ~ eas_z',data=g).fit()
    ci=m.conf_int().loc['eas_z']
    per[str(ph)]={'n':len(g),'slope':round(float(m.params['eas_z']),3),
                  'lo':round(float(ci[0]),3),'hi':round(float(ci[1]),3),
                  'p':float(m.pvalues['eas_z'])}
out={'feasibility_note':'EAS independent maternal lacks 1hG; China-discovery lead is single-phenotype marginal with allele flips -> not an independent third ancestry. Downgraded to interaction test on 24 pairs.',
     'n':len(df),'phenotypes':[str(x) for x in sorted(df.phen.unique())],
     'main_slope':round(float(m_main.params['eas_z']),3),
     'main_r2':round(float(m_main.rsquared),3),
     'interaction_LR':round(float(lr),3),'interaction_df':df_lr,'interaction_p':float(p_lr),
     'per_phenotype':per}
json.dump(out,open(f'{BASE}/expansion/hierarchy_interaction_results.json','w'),indent=1)
print('=== 思路N（降级）表型×祖先交互 ===')
print(f'n={len(df)}, 主斜率={out["main_slope"]}, R2={out["main_r2"]}')
print(f'交互 LR chi2={lr:.3f}, df={df_lr}, P={p_lr:.4g}')
for ph,v in per.items(): print(f'  {ph}: slope={v["slope"]} [{v["lo"]},{v["hi"]}] P={v["p"]:.3g}')
print('saved hierarchy_interaction_results.json')
