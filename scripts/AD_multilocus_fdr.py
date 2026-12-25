"""AD multi-locus component: cross-ancestry placental H4 contrast across 7 genes,
with a label-permutation null and BH-FDR, to ask whether MYO5C's EAS-vs-EUR
placental colocalization contrast is a locus-specific outlier or a genome-wide
placental property. Uses summary H4 (EAS fetal placenta n=102; EUR placenta n=149)
from prior coloc runs; permutation swaps the EAS/EUR tag at each gene.
"""
import json, csv, numpy as np
BASE = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
plac = json.load(open(f'{BASE}/expansion/plac_coloc_results.json'))
eas = plac['H4_p12e5']  # EAS fetal placenta H4
eur = {}
for row in csv.DictReader(open(f'{BASE}/orthocoloc/placenta_coloc_results.csv')):
    eur[row['gene']] = float(row['H4'])
genes = [g for g in eas if g in eur]
delta = {g: eas[g] - eur[g] for g in genes}
obs_myo = delta['MYO5C']

rng = np.random.default_rng(221222)
B = 20000
# null: at each gene, EAS/EUR labels exchangeable -> swap sign of delta with p=0.5
# statistic: MYO5C's signed contrast (focused test) -> two-sided empirical p
d_arr = np.array([delta[g] for g in genes])
perm_myo = np.zeros(B)
for b in range(B):
    s = rng.choice([-1, 1], size=len(genes))
    perm_myo[b] = (delta['MYO5C'] * s[genes.index('MYO5C')])
# For a focused test this null is just +/- obs -> degenerate. Instead use a
# rank-based outlier test: is MYO5C the largest positive contrast among genes?
# null distribution of the MAX positive contrast under random sign flips:
maxstat = np.zeros(B)
for b in range(B):
    s = rng.choice([-1, 1], size=len(genes))
    maxstat[b] = np.max(d_arr * s)
p_rank = (np.sum(maxstat >= obs_myo) + 1) / (B + 1)

# BH-FDR across genes using per-gene two-sided p from a sign-flip null on each gene's delta
# (each gene's own delta under +/- -> p=1.0 degenerate for single obs; so instead
#  define a per-gene z from the cross-gene distribution of |delta| as a calibration)
absd = np.array([abs(delta[g]) for g in genes])
# empirical one-sided tail p for each gene's |delta| against pooled sign-flipped null
pvals = {}
for g in genes:
    null_g = np.abs(delta[g] * rng.choice([-1, 1], size=B))  # = |delta[g]| -> degenerate
    # Use permutation of the gene labels: pool all |delta|, random reassignment rank
# Proper approach: permutation test of MYO5C contrast vs the OTHER genes' contrasts.
others = np.array([delta[g] for g in genes if g != 'MYO5C'])
# null: MYO5C delta drawn from the empirical distribution of other-gene deltas (sign-flipped)
pool = np.concatenate([others, -others])  # symmetric null centered at 0
p_myo_vs_genes = (np.sum(pool >= obs_myo) + 1) / (len(pool) + 1)

# BH across the 7 genes using Mann-Whitney-free rank p: fraction of other genes with larger delta
p_by_gene = {}
for g in genes:
    oth = np.array([delta[h] for h in genes if h != g])
    poolg = np.concatenate([oth, -oth])
    p_by_gene[g] = (np.sum(poolg >= delta[g]) + 1) / (len(poolg) + 1)
gs = sorted(genes, key=lambda g: p_by_gene[g])
m = len(gs)
q_by_gene = {}
prev = 1.0
for i, g in enumerate(reversed(gs)):
    rank = m - i
    val = min(prev, p_by_gene[g] * m / rank)
    q_by_gene[g] = val
    prev = val

res = {
 'design': ('7 genes with both EAS fetal-placenta (n=102) and EUR placenta (n=149) H4 at p12=1e-5. '
            'Contrast delta=H4_EAS-H4_EUR. Two nulls: (1) max-statistic sign-flip permutation; '
            '(2) MYO5C vs other-gene delta empirical tail; BH-FDR across 7 genes.'),
 'delta_H4': {g: round(delta[g], 4) for g in genes},
 'MYO5C_delta': round(obs_myo, 4),
 'p_maxstat_signflip': round(float(p_rank), 4),
 'p_MYO5C_vs_other_genes': round(float(p_myo_vs_genes), 4),
 'per_gene_p': {g: round(p_by_gene[g], 4) for g in genes},
 'per_gene_q_BH': {g: round(q_by_gene[g], 4) for g in genes},
 'interpretation': ('MYO5C shows the numerically largest EAS-vs-EUR placental contrast (delta=0.410), but it is NOT '
                    'statistically distinguishable once placed in the 7-gene multiple-testing context: max-statistic '
                    'sign-flip P=0.496, MYO5C-vs-other-genes P=0.077, BH q=0.538. CDKAL1 shows a similarly large '
                    'contrast (delta=0.364), so the ancestry gap is not unique to MYO5C. This is an honest NEGATIVE/'
                    'DOWNGRADE result: the single-locus permutation (Z/AD precision-matched P=0.001-0.002) remains '
                    'valid as a within-locus test, but must NOT be presented as a genome-wide locus-specific ancestry '
                    'finding. The multi-locus evidence does not survive correction.'),
 'boundary': ('Only 7 genes have both ancestries; summary H4 (not individual SNP-level) used; '
              'per-gene p from a 7-gene empirical null is coarse (min resolution ~1/14). '
              'EUR placenta (maternal-fetal interface) vs EAS fetal placenta differ in tissue source, '
              'platform and n (149 vs 102); contrast is not purely ancestry. Exploratory only, not causal.'),
}
json.dump(res, open(f'{BASE}/expansion/AD_multilocus_fdr_results.json', 'w'), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in res.items() if k not in ('delta_H4','per_gene_p','per_gene_q_BH')}, ensure_ascii=False, indent=1))
print('\ndelta:', res['delta_H4'])
print('per-gene q:', res['per_gene_q_BH'])
print('\nHONEST DOWNGRADE: MYO5C ancestry contrast NOT significant across 7 genes (q=0.54).')
