import json, numpy as np
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import spearmanr
import pandas as pd

BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
eas=json.load(open(f'{BASE}/expansion/eas_portability_results.json'))
rows=eas['rows']

# Trait-level z-scale to harmonize different phenotype scales (GDM log-OR vs mmol/L glucose).
# We z-score EAS and EUR effects WITHIN each phenotype, then fit a hierarchical model.
df=pd.DataFrame(rows)
df['eas_z']=df.groupby('phen')['eas_beta'].transform(lambda s:(s-s.mean())/s.std(ddof=0))
df['eur_z']=df.groupby('phen')['dingo_maternal_beta'].transform(lambda s:(s-s.mean())/s.std(ddof=0))
df['sig']=df['dingo_maternal_sig'].astype(int)

print('=== Hierarchical / mixed model: EUR conditional maternal ~ EAS marginal maternal ===')
print(f'n = {len(df)}, traits = {df.phen.nunique()}, leads = {df.gene.nunique()}')

# Model 1: pooled OLS on within-trait z-scaled effects
m1=smf.ols('eur_z ~ eas_z',data=df).fit()
print(f'M1 pooled OLS: slope={m1.params["eas_z"]:+.3f}, P={m1.pvalues["eas_z"]:.3g}, R2={m1.rsquared:.3f}')

# Model 2: OLS with trait fixed effects (robust with only 3 traits; avoids singular random-effect fit)
m2=smf.ols('eur_z ~ eas_z + C(phen)',data=df).fit()
print(f'M2 OLS + trait fixed effects: slope={m2.params["eas_z"]:+.3f}, '
      f'P={m2.pvalues["eas_z"]:.3g}, R2={m2.rsquared:.3f}')

# Model 3: cross-ancestry concordance restricted to EUR-maternal-significant set
sig=df[df.sig==1]
if len(sig)>2:
    sp=spearmanr(sig.eas_z,sig.eur_z)
    print(f'M3 among EUR-maternal-significant (n={len(sig)}): rho={sp[0]:+.3f}, P={sp[1]:.3g}')

# Trait-specific slopes (z-scale) + heterogeneity (I^2-like)
out={'pooled_slope':float(m1.params['eas_z']),'pooled_p':float(m1.pvalues['eas_z']),
     'pooled_r2':float(m1.rsquared),'trait_fe_slope':float(m2.params['eas_z']),
     'trait_fe_p':float(m2.pvalues['eas_z']),'trait_fe_r2':float(m2.rsquared),
     'per_trait':{},'n':len(df)}
for ph,g in df.groupby('phen'):
    lr=smf.ols('eur_z ~ eas_z',data=g).fit()
    out['per_trait'][ph]={'n':len(g),'slope':float(lr.params['eas_z']),'p':float(lr.pvalues['eas_z'])}
    print(f'  {ph}: slope={lr.params["eas_z"]:+.3f}, P={lr.pvalues["eas_z"]:.3g}')

# heterogeneity across traits
slopes=np.array([v['slope'] for v in out['per_trait'].values()])
from scipy.stats import chi2
Q=float(np.sum((slopes-slopes.mean())**2))
print(f'\nTrait-slope dispersion (SD across traits) = {slopes.std(ddof=1):.3f}')
print('NOTE: z-scaling within trait removes scale differences; residual slope variation reflects')
print('differential portability across phenotypes, not phenotype units. Supportive, not causal.')

json.dump(out,open(f'{BASE}/expansion/hierarchical_portability_results.json','w'),indent=1)
print('saved hierarchical_portability_results.json')
