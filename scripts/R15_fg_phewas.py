import json, math, os, time
from scipy import stats
import R15_fg_sparse as S
D = os.path.dirname(os.path.abspath(__file__))
leads = json.load(open('/workspace/GDM_evidence_boundary_repo/results/R12_gendip_replication.json'))['leads']
disc = {l['rsid']: l['discovery'] for l in leads}
gene_of = {l['rsid']: l['gene'] for l in leads}

ENDPOINTS = [
    ('GEST_DIABETES', 'Gestational diabetes (positive control)', 'pregnancy'),
    ('O15_GESTAT_HYPERT', 'Gestational hypertension', 'pregnancy'),
    ('O15_HYPTENSPREG', 'Pregnancy hypertension', 'pregnancy'),
    ('O15_PREECLAMPS', 'Pre-eclampsia', 'pregnancy'),
    ('O15_PRE_OR_ECLAMPSIA', 'Pre-eclampsia or eclampsia', 'pregnancy'),
    ('O15_PREEC_OR_FETGRO', 'Pre-eclampsia or poor fetal growth', 'pregnancy'),
    ('O15_ECLAMPSIA', 'Eclampsia', 'pregnancy'),
    ('O15_PRETERM', 'Preterm labour and delivery', 'pregnancy'),
    ('O15_PLAC_PRAEVIA', 'Placenta praevia', 'pregnancy'),
    ('O15_PLAC_PREMAT_SEPAR', 'Abruptio placentae', 'pregnancy'),
    ('O15_MEMBR_PREMAT_RUPT', 'Premature rupture of membranes', 'pregnancy'),
    ('T2D', 'Type 2 diabetes (non-pregnancy control)', 'metabolic'),
    ('E4_OBESITY', 'Obesity (non-pregnancy control)', 'metabolic'),
    ('I9_HYPTENS', 'Hypertension (non-pregnancy control)', 'metabolic'),
    ('E4_HYPERCHOL', 'Hypercholesterolaemia (non-pregnancy control)', 'metabolic'),
]
_prev = f'{D}/R15_fg_phewas.json'
_done = {}
if os.path.exists(_prev):
    try:
        _done = {e['endpoint']: e for e in json.load(open(_prev))['endpoints'] if e.get('status') == 'OK'}
    except Exception:
        _done = {}
out = {'method': 'Exact-rsID lookup in FinnGen R13 (GRCh38) BGZF/tabix via tbi-linear-index targeted byte ranges; '
                 'beta is on ALT allele; reoriented onto Gu2025 discovery effect allele (=REF) by sign=+1 if disc_ea==FG_alt else -1 if disc_ea==FG_ref; '
                 'per-endpoint binomial tests against 0.5 (direction) and 0.05 (nominal P), and Spearman on signed z vs GDM z are '
                 'descriptive pleiotropy/external-validity checks, NOT causal inference or independent GDM replication.',
       'endpoints': []}
for ep, label, group in ENDPOINTS:
    if ep in _done:
        out['endpoints'].append(_done[ep])
        print('CACHED', ep, flush=True)
        continue
    t0 = time.time()
    try:
        hits, nm, nb = S.fetch_endpoint(ep)
    except Exception as e:
        print('ERR', ep, e, flush=True)
        out['endpoints'].append(dict(endpoint=ep, label=label, group=group, status='ERROR', error=str(e)))
        continue
    rows = []
    for rs, h in hits.items():
        d = disc[rs]
        ea, oa = d['ea'].upper(), d['oa'].upper()
        sign = 1 if h['alt'].upper() == ea else (-1 if h['ref'].upper() == ea else None)
        if sign is None:
            rows.append(dict(gene=gene_of[rs], rsid=rs, status='ALLELE_MISMATCH', fg=h))
            continue
        ba = sign * h['beta']
        zd = d['beta'] / d['se']
        ze = ba / h['sebeta']
        rows.append(dict(gene=gene_of[rs], rsid=rs, status='OK', sign=sign,
                         disc_beta=d['beta'], disc_se=d['se'], disc_p=d['p'],
                         fg_ref=h['ref'], fg_alt=h['alt'], fg_nearest=h['nearest'],
                         fg_beta=h['beta'], fg_se=h['sebeta'], fg_p=h['pval'], fg_af=h['af_alt'],
                         beta_aligned=ba, same_direction=(ba * d['beta'] > 0), nominal=(h['pval'] < 0.05),
                         z_disc=zd, z_fg=ze))
    ok = [r for r in rows if r['status'] == 'OK']
    ndir = sum(r['same_direction'] for r in ok)
    nnom = sum(r['nominal'] for r in ok)
    bd = stats.binomtest(ndir, len(ok), 0.5, alternative='two-sided').pvalue if ok else None
    bn = stats.binomtest(nnom, len(ok), 0.05, alternative='greater').pvalue if ok else None
    rho = stats.spearmanr([r['z_disc'] for r in ok], [r['z_fg'] for r in ok]).statistic if len(ok) > 2 else None
    pr = stats.spearmanr([r['z_disc'] for r in ok], [r['z_fg'] for r in ok]).pvalue if len(ok) > 2 else None
    rec = dict(endpoint=ep, label=label, group=group, status='OK', n_ok=len(ok),
               n_same_direction=ndir, direction_binom_p=bd, n_nominal=nnom, nominal_binom_p=bn,
               spearman_rho=rho, spearman_p=pr, spans=nm, bytes_downloaded=nb, seconds=round(time.time()-t0,1),
               rows=rows)
    out['endpoints'].append(rec)
    print(f"{ep:26s} n={len(ok)} dir={ndir} nom={nnom} binomP={bn:.4g} rho={rho:.3f} sec={rec['seconds']}", flush=True)
    json.dump(out, open(f'{D}/R15_fg_phewas.json','w'), indent=1)
# group summaries
preg = [e for e in out['endpoints'] if e.get('group')=='pregnancy' and e.get('status')=='OK']
met = [e for e in out['endpoints'] if e.get('group')=='metabolic' and e.get('status')=='OK']
out['group_summary'] = {
    'pregnancy_nominal_counts': [e['n_nominal'] for e in preg],
    'metabolic_nominal_counts': [e['n_nominal'] for e in met],
    'pregnancy_mean_nominal': sum(e['n_nominal'] for e in preg)/len(preg),
    'metabolic_mean_nominal': sum(e['n_nominal'] for e in met)/len(met),
    'pregnancy_mean_dir': sum(e['n_same_direction'] for e in preg)/len(preg),
    'metabolic_mean_dir': sum(e['n_same_direction'] for e in met)/len(met),
}
json.dump(out, open(f'{D}/R15_fg_phewas.json','w'), indent=1)
print('DONE', out['group_summary'], flush=True)
