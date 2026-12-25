import gzip, json, os, math
from scipy import stats
D = os.path.dirname(os.path.abspath(__file__))
REPO = '/workspace/GDM_evidence_boundary_repo'
leads = json.load(open(f'{REPO}/results/R12_gendip_replication.json'))['leads']
rank = json.load(open(f'{REPO}/results/drug_priority_results.json'))['ranking']
rank_map = {r['gene']: r for r in rank}

def scan(path, id_col, chr_col, pos_col, ea_col, nea_col, beta_col, se_col, p_col, n_col=None):
    rsids = {l['rsid'] for l in leads}
    found = {}
    with gzip.open(path, 'rt') as f:
        h = f.readline().rstrip().split()
        ix = {c: i for i, c in enumerate(h)}
        for line in f:
            p = line.rstrip().split()
            if p[ix[id_col]] in rsids:
                d = dict(chr=p[ix[chr_col]], pos=int(p[ix[pos_col]]), ea=p[ix[ea_col]].upper(),
                         nea=p[ix[nea_col]].upper(), beta=float(p[ix[beta_col]]),
                         se=float(p[ix[se_col]]), p=float(p[ix[p_col]]))
                if n_col:
                    d['n'] = int(float(p[ix[n_col]]))
                found[p[ix[id_col]]] = d
    return found

datasets = {
    'EGG_maternal_birthweight_2019': dict(
        path=f'{D}/egg_maternal_bw_2019.txt.gz', id_col='SNP', chr_col='chr', pos_col='pos',
        ea_col='ea', nea_col='nea', beta_col='beta', se_col='se', p_col='p', n_col='n'),
    'EGG_maternal_placental_weight_2023': dict(
        path=f'{D}/egg_maternal_pw_2023.txt.gz', id_col='MarkerName', chr_col='chr', pos_col='pos',
        ea_col='Allele1', nea_col='Allele2', beta_col='Effect', se_col='StdErr', p_col='P-value', n_col='TOTALSAMPLESIZE'),
}
out = {'method': 'Lead-level allele-aware cross-trait lookup in independent EGG maternal GWAS (GRCh37); '
                 'sign = +1 if EGG effect allele matches Gu2025 discovery effect allele, -1 if other allele; '
                 'binomial tests against 0.5 (direction) and 0.05 (nominal P) baselines; '
                 'Spearman rank correlation on signed z-scores is a descriptive concordance metric, not causal inference.',
       'datasets': {}}
for name, cfg in datasets.items():
    if not os.path.exists(cfg['path']):
        print('MISSING', name)
        continue
    try:
        hits = scan(cfg.pop('path'), **cfg)
    except Exception as e:
        print('ERR', name, e)
        continue
    rows = []
    for l in leads:
        disc = l['discovery']
        e = hits.get(l['rsid'])
        if not e:
            rows.append(dict(gene=l['gene'], rsid=l['rsid'], status='NOT_FOUND'))
            continue
        ea, oa = disc['ea'].upper(), disc['oa'].upper()
        sign = 1 if e['ea'] == ea else (-1 if e['ea'] == oa else None)
        if sign is None:
            rows.append(dict(gene=l['gene'], rsid=l['rsid'], status='ALLELE_MISMATCH', egg=e))
            continue
        ba = sign * e['beta']
        zd = disc['beta'] / disc['se']
        ze = ba / e['se']
        rows.append(dict(gene=l['gene'], rsid=l['rsid'], status='OK', sign=sign,
                         disc_beta=disc['beta'], disc_se=disc['se'], disc_p=disc['p'],
                         egg_ea=e['ea'], egg_nea=e['nea'], egg_beta=e['beta'], egg_se=e['se'],
                         egg_p=e['p'], egg_n=e.get('n'), beta_aligned=ba,
                         same_direction=(ba * disc['beta'] > 0), nominal=(e['p'] < 0.05),
                         z_disc=zd, z_egg=ze,
                         trans_rank=rank_map.get(l['gene'], {}).get('score')))
    ok = [r for r in rows if r['status'] == 'OK']
    ndir = sum(r['same_direction'] for r in ok)
    nnom = sum(r['nominal'] for r in ok)
    from scipy.stats import binomtest, spearmanr
    bd = binomtest(ndir, len(ok), 0.5, alternative='two-sided').pvalue
    bn = binomtest(nnom, len(ok), 0.05, alternative='greater').pvalue
    rho = spearmanr([r['z_disc'] for r in ok], [r['z_egg'] for r in ok]).statistic if len(ok) > 2 else None
    prho = spearmanr([r['z_disc'] for r in ok], [r['z_egg'] for r in ok]).pvalue if len(ok) > 2 else None
    summary = dict(n_total=len(leads), n_ok=len(ok), n_same_direction=ndir,
                   direction_binom_p=bd, n_nominal=nnom, nominal_binom_p=bn,
                   spearman_rho=rho, spearman_p=prho)
    out['datasets'][name] = dict(summary=summary, rows=rows)
    print('===', name, summary, flush=True)
    for r in rows:
        if r['status'] == 'OK':
            print(' ', r['gene'], r['rsid'], 'dir', r['same_direction'], 'nom', r['nominal'],
                  'eggP', f"{r['egg_p']:.3g}", 'beta_al', round(r['beta_aligned'], 5), flush=True)
        else:
            print(' ', r['gene'], r['rsid'], r['status'], flush=True)
json.dump(out, open(f'{D}/R14_egg_cross_trait.json', 'w'), indent=1)
