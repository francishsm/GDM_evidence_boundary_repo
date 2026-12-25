# -*- coding: utf-8 -*-
"""思路U：效能校正的跨祖先可移植性元回归。
对每个 lead×表型：EAS边际母体(beta,se~由p与beta推) vs EUR条件母体(beta,SE_M_ADJ)。
以 EUR 效应精度 1/SE^2 为权重做加权最小二乘(WLS)：
  eur_z ~ eas_z  (表内 z-scaling)
再按 EAS N 中位数分高低两组，比较斜率；并做"精度加权 vs 等权"斜率对比，
检验小样本 lead 是否夸大可移植性。
边界：仅3表型×8lead，且 EAS 为边际/EUR为条件，斜率只反映可移植性非因果。
"""
import json, numpy as np, pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import spearmanr
BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
eas=json.load(open(f'{BASE}/expansion/eas_portability_results.json'))['rows']
dingo=json.load(open(f'{BASE}/expansion/dingo_leads_raw.json'))
rows=[]
for r in eas:
    dd=dingo.get(r['phen'],{}).get(r['rsid'])
    if not dd: continue
    se_eur=float(dd['SE_M_ADJ'])
    # EAS se 由 beta 与 p 反推: z=sqrt(chi2); 用 norm.isf(p/2)
    from scipy.stats import norm
    z=abs(norm.isf(r['eas_p']/2))
    se_eas=abs(r['eas_beta'])/z if z>0 else np.nan
    rows.append(dict(gene=r['gene'],phen=r['phen'],eas_beta=r['eas_beta'],eas_N=r['eas_N'],
                     eur_beta=r['dingo_maternal_beta'],se_eur=se_eur,se_eas=se_eas))
df=pd.DataFrame(rows)
df['eas_z']=df.groupby('phen')['eas_beta'].transform(lambda s:(s-s.mean())/s.std(ddof=0))
df['eur_z']=df.groupby('phen')['eur_beta'].transform(lambda s:(s-s.mean())/s.std(ddof=0))
df['prec_eur']=1/df['se_eur']**2
df['prec_eas']=1/df['se_eas']**2

# 等权 OLS
m_eq=smf.ols('eur_z ~ eas_z',data=df).fit()
# 精度加权 WLS (EUR 条件母体精度)
m_w=smf.wls('eur_z ~ eas_z',data=df,weights=df['prec_eur']).fit()
# 合并精度权重 1/(var_eas_z-ish + var_eur_z-ish) 用原始尺度精度做代理
w_comb=1/(df['se_eas']**2+df['se_eur']**2)
m_c=smf.wls('eur_z ~ eas_z',data=df,weights=w_comb).fit()

# 按 EAS N 分高低组
med=df['eas_N'].median()
hi=df[df['eas_N']>=med]; lo=df[df['eas_N']<med]
m_hi=smf.ols('eur_z ~ eas_z',data=hi).fit(); m_lo=smf.ols('eur_z ~ eas_z',data=lo).fit()

# 效能-残差相关：斜率残差 vs EAS N (检验小样本是否偏离)
df['resid']=m_eq.resid.values
rho=spearmanr(df['eas_N'],np.abs(df['resid']))

out={'n':len(df),'eas_N_median':int(med),
 'ols_slope':round(float(m_eq.params['eas_z']),3),'ols_p':float(m_eq.pvalues['eas_z']),
 'wls_eurprec_slope':round(float(m_w.params['eas_z']),3),'wls_eurprec_p':float(m_w.pvalues['eas_z']),
 'wls_combprec_slope':round(float(m_c.params['eas_z']),3),'wls_combprec_p':float(m_c.pvalues['eas_z']),
 'slope_hiN':round(float(m_hi.params['eas_z']),3),'n_hi':len(hi),
 'slope_loN':round(float(m_lo.params['eas_z']),3),'n_lo':len(lo),
 'rho_N_vs_absresid':round(float(rho[0]),3),'rho_p':float(rho[1])}
json.dump(out,open(f'{BASE}/expansion/power_meta_regression_results.json','w'),indent=1)
print('=== 思路U 效能校正元回归 ===')
for k in ['ols_slope','wls_eurprec_slope','wls_combprec_slope','slope_hiN','slope_loN']:
    print(f'  {k}={out[k]}')
print(f'  rho(N, |resid|)={out["rho_N_vs_absresid"]}, P={out["rho_p"]:.3g}')
print('saved power_meta_regression_results.json')
