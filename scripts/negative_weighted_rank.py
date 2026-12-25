import json, numpy as np
from scipy.stats import spearmanr, rankdata

BASE='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
ta=json.load(open(f'{BASE}/expansion/tractability_attribution_results.json'))
plac=json.load(open(f'{BASE}/expansion/placenta_eqtl_results.json'))
placemeta=json.load(open(f'{BASE}/expansion/null_results_meta_results.json'))

# Baseline score from evidence tier A/B/C (as used in manuscript)
tier_score={'A':3,'B':2,'C':1}
rows={r['gene']:r for r in ta['rows']}
plac_rows={r['gene']:r for r in plac['rows']}

# Negative-evidence indicators per gene (each is a documented NULL, not fabricated)
def neg_flags(g):
    f={}
    # 1) placenta bulk coloc (European): H4 low for all 7 tested; gene-specific where available
    #    null = no strong colocalization => penalty applies uniformly to tested genes
    f['placenta_coloc_null']=1.0   # documented null (manuscript 3.21)
    # 2) ancestry-matched placenta eQTL: lead SNP is weak eQTL (mlogp<1) => penalty
    pr=plac_rows.get(g)
    lm = pr['lead_snp_eqtl_mlogp'] if pr else None
    f['placenta_eqtl_weak']= 1.0 if (lm is None or lm<1) else 0.0
    # 3) drug tractability null: no modality => penalty
    f['no_tractability']= 1.0 if len(rows[g]['modalities'])==0 else 0.0
    return f

genes=sorted(rows.keys())
base=np.array([tier_score[rows[g]['tier']] for g in genes],dtype=float)
flags=np.array([[list(neg_flags(g).values()) for g in genes]],dtype=float).reshape(len(genes),-1)
# penalty vector weight lambda; each negative flag subtracts lambda
def score(lam):
    return base - lam*flags.sum(axis=1)

print('=== Negative-evidence-weighted credibility re-ranking ===')
print(f'genes: {genes}')
print(f'baseline tier scores: {dict(zip(genes,base.astype(int)))}')
print('negative flags per gene (coloc/eQTL/tract):')
for g,f in zip(genes,[neg_flags(x) for x in genes]):
    print(f'  {g:8s} {list(f.values())}')

baseline_order=rankdata(-base,method='min').astype(int)
results={}
for lam in [0,0.25,0.5,1.0]:
    s=score(lam)
    order=rankdata(-s,method='min').astype(int)
    rho=spearmanr(base,s)[0]
    top=sorted(zip(genes,s),key=lambda x:-x[1])[:4]
    results[str(lam)]={'scores':dict(zip(genes,[round(float(x),3) for x in s])),
                       'rho_vs_baseline':round(float(rho),3),
                       'top4':[x[0] for x in top]}
    print(f'\nlambda={lam}: rho_vs_baseline={rho:.3f}, top4={[x[0] for x in top]}')

# key question: does KCNJ11 (manuscript top) remain top under all penalties?
kc_idx=genes.index('KCNJ11')
rank_kc={lam:rankdata(-score(lam),method='min').astype(int)[kc_idx] for lam in [0,0.25,0.5,1.0]}
print(f'\nKCNJ11 rank across lambdas: {rank_kc}')
# Spearman stability across all lambda pairs
rhos=[]
for a in [0,0.25,0.5,1.0]:
    for b in [0,0.25,0.5,1.0]:
        if a<b: rhos.append(spearmanr(score(a),score(b))[0])
print(f'min pairwise rank correlation across lambdas = {min(rhos):.3f}')

json.dump({'genes':genes,'baseline':{g:int(v) for g,v in zip(genes,base)},
           'flags':{g:{k:float(v) for k,v in neg_flags(g).items()} for g in genes},
           'lambda_results':{k:{kk:(vv if not isinstance(vv,list) else [str(x) for x in vv])
                                 for kk,vv in v.items()} for k,v in results.items()},
           'kcnj11_rank':{str(k):int(v) for k,v in rank_kc.items()},
           'min_pairwise_rho':round(float(min(rhos)),3)},
          open(f'{BASE}/expansion/negative_weighted_rank_results.json','w'),indent=1)
print('saved negative_weighted_rank_results.json')
