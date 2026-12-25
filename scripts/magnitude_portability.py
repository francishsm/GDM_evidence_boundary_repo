import json, numpy as np
from scipy.stats import spearmanr, pearsonr, linregress

d = json.load(open('eas_portability_results.json'))
rows = d['rows']

# EAS beta = marginal maternal effect (per-allele, log-OR for GDM or mmol/L-ish for glycemia)
# DINGO maternal beta = conditional maternal effect. Different scaling & conditioning.
# We test: (1) rank correlation of magnitudes; (2) through-origin regression slope per trait;
# (3) whether margin-based absolute magnitudes track each other across the 3 traits.
print('=== cross-ancestry magnitude portability (EAS marginal vs EUR conditional maternal) ===')
by_trait = {}
for r in rows:
    by_trait.setdefault(r['phen'], []).append(r)

out = {'per_trait': {}, 'overall': {}}
for ph, rs in by_trait.items():
    x = np.array([r['eas_beta'] for r in rs])
    y = np.array([r['dingo_maternal_beta'] for r in rs])
    sp = spearmanr(x, y)
    pe = pearsonr(x, y)
    lr = linregress(x, y) if len(set(x)) > 1 else None
    info = {
        'n': len(rs),
        'spearman_rho': sp[0], 'spearman_p': sp[1],
        'pearson_r': pe[0], 'pearson_p': pe[1],
        'slope': lr.slope if lr else None,
        'slope_p': lr.pvalue if lr else None,
        'r2': lr.rvalue**2 if lr else None,
    }
    out['per_trait'][ph] = info
    print(f"  {ph:4s} n={len(rs)} rho={sp[0]:+.3f}(p={sp[1]:.3g}) "
          f"r={pe[0]:+.3f}(p={pe[1]:.3g}) slope={lr.slope:+.3f}(p={lr.pvalue:.3g})" if lr else '')

# overall
x = np.array([r['eas_beta'] for r in rows])
y = np.array([r['dingo_maternal_beta'] for r in rows])
sp = spearmanr(x, y); pe = pearsonr(x, y); lr = linregress(x, y)
out['overall'] = {
    'n': len(rows), 'spearman_rho': sp[0], 'spearman_p': sp[1],
    'pearson_r': pe[0], 'pearson_p': pe[1],
    'slope': lr.slope, 'slope_p': lr.pvalue, 'r2': lr.rvalue**2,
}
print(f"  OVERALL n={len(rows)} rho={sp[0]:+.3f}(p={sp[1]:.3g}) "
      f"r={pe[0]:+.3f}(p={pe[1]:.3g}) slope={lr.slope:+.3f}(p={lr.pvalue:.3g}) R2={lr.rvalue**2:.3f}")

# ---- ratio of slopes across traits: is scaling portable? ----
print('\n=== slope ratio across traits (scaling portability) ===')
slopes = {ph: v['slope'] for ph, v in out['per_trait'].items() if v['slope'] is not None}
print('  slopes:', {k: round(v,3) for k,v in slopes.items()})
if slopes:
    vals = np.array(list(slopes.values()))
    print(f'  slope range {vals.min():.3f}-{vals.max():.3f}, CV={vals.std()/abs(vals.mean()):.2f}')

# ---- important caveat: EAS marginal vs EUR conditional => slope != 1 expected ----
print('\nNOTE: EAS = marginal maternal effect; EUR DINGO = conditional maternal effect.')
print('Different conditioning and phenotype scaling => slope is NOT expected to equal 1;')
print('only rank/magnitude concordance is interpretable, as supportive (non-replication) evidence.')

json.dump(out, open('magnitude_portability_results.json','w'), indent=1)
print('\nSaved magnitude_portability_results.json')
