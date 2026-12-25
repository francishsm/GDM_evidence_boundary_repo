import json, math
from scipy.stats import norm, binomtest

d = json.load(open('cross_phenotype_mf_results.json'))
recs = d['records']

# ---- 1) enumerate bidirectional-opposite combinations ----
def opp_type(r):
    """maternal & fetal effects opposite in sign"""
    return r['beta_m'] * r['beta_f'] < 0

opp_nom = []   # both nominal significant + opposite
opp_m_significant = []  # maternal FDR significant, fetal opposite direction (any sig)
for r in recs:
    if opp_type(r):
        entry = {k: r[k] for k in ('gene','rsid','phen','beta_m','se_m','z_m','p_m',
                                   'beta_f','se_f','z_f','p_f','q_m','q_f',
                                   'pattern_nominal','pattern_fdr')}
        opp_nom.append(entry)

print('=== all opposite-direction lead x phenotype combinations ===')
for e in opp_nom:
    both_sig = e['p_m'] < 0.05 and e['p_f'] < 0.05
    print(f"  {e['gene']:8s} {e['phen']:4s} beta_m={e['beta_m']:+.4f}(p={e['p_m']:.2g}) "
          f"beta_f={e['beta_f']:+.4f}(p={e['p_f']:.2g}) "
          f"{'BOTH-SIG' if both_sig else ''} {e['pattern_fdr']}")
print(f'total opposite-direction combos: {len(opp_nom)}')

# ---- 2) Wald test for maternal-vs-fetal effect difference ----
# treat M and F effect estimates as independent (conservative caveat noted):
# var(diff)=se_m^2+se_f^2 ; z=(beta_m-beta_f)/sqrt(var)
print('\n=== Wald test beta_M - beta_F (independence assumption) ===')
diff_rows = []
for e in opp_nom:
    var = e['se_m']**2 + e['se_f']**2
    zdiff = (e['beta_m'] - e['beta_f']) / math.sqrt(var)
    pdiff = norm.sf(abs(zdiff)) * 2
    diff_rows.append({**e, 'beta_diff': e['beta_m']-e['beta_f'], 'se_diff': math.sqrt(var),
                      'z_diff': zdiff, 'p_diff': pdiff})
    print(f"  {e['gene']:8s} {e['phen']:4s} diff={e['beta_m']-e['beta_f']:+.4f} "
          f"z={zdiff:+.2f} p={pdiff:.2g}")

# ---- 3) sign consistency: is maternal effect consistently larger in magnitude? ----
# among opposite pairs, count |beta_m|>|beta_f|
mag_m_larger = sum(1 for e in opp_nom if abs(e['beta_m']) > abs(e['beta_f']))
print(f'\n|beta_M|>|beta_F| in {mag_m_larger}/{len(opp_nom)} opposite pairs')

# ---- 4) restrict to both-nominal-significant opposite pairs (strongest evidence) ----
both = [e for e in opp_nom if e['p_m'] < 0.05 and e['p_f'] < 0.05]
print(f'\nboth-nominal-significant opposite pairs: {len(both)}')
for e in both:
    print(f"  {e['gene']} {e['phen']}: M={e['beta_m']:+.4f}(p={e['p_m']:.3g}), "
          f"F={e['beta_f']:+.4f}(p={e['p_f']:.3g})")

# ---- 5) paradox framing: what would imprinting predict vs what we see ----
# Imprinting hypothesis: if lead acts only via fetal genotype (imprinted), conditional
# maternal effect should ~0 after adjusting fetal. Opposite-direction maternal & fetal
# effects are consistent with distinct maternal (maternal environment) and fetal
# (fetal genome) pathways, NOT with a single imprinted locus. We test whether maternal
# effect remains significant when fetal is significant (both-sig opposite => two-pathway).
both_m_sig = [e for e in both if e['q_m'] < 0.05]
print(f'\nboth-sig opposite pairs where maternal also FDR-significant: {len(both_m_sig)}')
for e in both_m_sig:
    print(f"  {e['gene']} {e['phen']}: q_m={e['q_m']:.3g}, q_f={e['q_f']:.3g}")

result = {
    'n_opposite': len(opp_nom),
    'n_both_nominal_sig_opposite': len(both),
    'mag_m_larger': mag_m_larger,
    'opposite_rows': diff_rows,
}
json.dump(result, open('bidirectional_loci_results.json','w'), indent=1)
print('\nSaved bidirectional_loci_results.json')
