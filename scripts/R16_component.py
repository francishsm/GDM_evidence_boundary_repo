"""R16: Lead-level lookup of the 11 Chinese-discovery GDM leads in the GWAS-by-subtraction
T2D-independent component summary statistics (Genome Medicine 2026, PMID 42174728,
Zenodo 10.5281/zenodo.19532939). Classifies each lead: T2D-independent (pregnancy-specific)
vs T2D-dependent/other by exact rsID supplement tables + component-level nominal evidence."""
import gzip, json, os
from scipy import stats
D = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r16'
REPO = '/workspace/GDM_evidence_boundary_repo'
leads = json.load(open(f'{REPO}/results/R12_gendip_replication.json'))['leads']
rank = {r['gene']: r for r in json.load(open(f'{REPO}/results/drug_priority_results.json'))['ranking']}

# Supplement classification (MOESM1 Table S1 replication GWS leads of T2D-independent component)
S1_T2D_INDEP = {'rs10466351': dict(beta=-0.77501327547083, se=0.0415129864558224,
                                   p=8.82021012806627e-78, pos38=92697981, ea='C')}

rsids = {l['rsid'] for l in leads}
found = {}
path = f'{D}/Non_T2D_GDM.txt.gz'
with gzip.open(path, 'rt') as f:
    h = f.readline().split()
    ix = {c.strip(): i for i, c in enumerate(h)}
    print('cols', h)
    for line in f:
        p = line.rstrip().split()
        if p[ix['SNP']] in rsids:
            found[p[ix['SNP']]] = dict(chr=p[ix['CHR']], pos=int(p[ix['BP']]),
                ea=p[ix['A1']].upper(), nea=p[ix['A2']].upper(), maf=float(p[ix['MAF']]),
                beta=float(p[ix['est']]), se=float(p[ix['SE']]), p=float(p[ix['Pval_Estimate']]))
print('component hits', len(found), '/', len(rsids), flush=True)

rows = []
for l in leads:
    disc = l['discovery']
    e = found.get(l['rsid'])
    indep = S1_T2D_INDEP.get(l['rsid'])
    if not e:
        rows.append(dict(gene=l['gene'], rsid=l['rsid'], status='NOT_FOUND',
                         supplement_t2d_independent=bool(indep)))
        continue
    ea, oa = disc['ea'].upper(), disc['oa'].upper()
    sign = 1 if e['ea'] == ea else (-1 if e['ea'] == oa else None)
    if sign is None:
        rows.append(dict(gene=l['gene'], rsid=l['rsid'], status='ALLELE_MISMATCH',
                         comp=e, supplement_t2d_independent=bool(indep)))
        continue
    ba = sign * e['beta']
    rows.append(dict(gene=l['gene'], rsid=l['rsid'], status='OK', sign=sign,
        disc_beta=disc['beta'], disc_se=disc['se'], disc_p=disc['p'],
        comp_ea=e['ea'], comp_beta=e['beta'], comp_se=e['se'], comp_p=e['p'],
        beta_aligned=ba, same_direction=(ba * disc['beta'] > 0), nominal=(e['p'] < 0.05),
        z_disc=disc['beta'] / disc['se'], z_comp=ba / e['se'],
        supplement_t2d_independent=bool(indep),
        trans_rank=rank.get(l['gene'], {}).get('score')))

ok = [r for r in rows if r['status'] == 'OK']
ndir = sum(r['same_direction'] for r in ok)
nnom = sum(r['nominal'] for r in ok)
bd = stats.binomtest(ndir, len(ok), 0.5, alternative='two-sided').pvalue
bn = stats.binomtest(nnom, len(ok), 0.05, alternative='greater').pvalue
rho = stats.spearmanr([r['z_disc'] for r in ok], [r['z_comp'] for r in ok])
summary = dict(
    n_total=len(leads), n_ok=len(ok), n_same_direction=ndir, direction_binom_p=bd,
    n_nominal=nnom, nominal_binom_p=bn, spearman_rho=rho.statistic, spearman_p=rho.pvalue,
    n_supplement_t2d_independent=sum(r.get('supplement_t2d_independent') for r in rows))
out = dict(
    method='Lead-level lookup of 11 Gu2025 Chinese-discovery GDM leads in the GWAS-by-subtraction '
           'T2D-independent component summary statistics (Genome Medicine 2026, PMID 42174728, '
           'Zenodo 10.5281/zenodo.19532939, FinnGen R11 input, linear-logistic subtraction residual). '
           'Classification cross-referenced with MOESM1 Table S1 (replication-stage GWS leads of the '
           'T2D-independent component). Direction/nominal binomial tests and Spearman signed-z '
           'correlation are descriptive component-decomposition metrics, NOT causal inference and NOT '
           'independent GDM replication.',
    source='https://zenodo.org/records/19532939 Non_T2D_GDM.txt.gz (308.8 MB)',
    supplement_S1_t2d_independent_leads=S1_T2D_INDEP, summary=summary, rows=rows)
print(json.dumps(summary, indent=1))
for r in rows:
    if r['status'] == 'OK':
        print(' ', r['gene'], r['rsid'], 'dir', r['same_direction'], 'nom', r['nominal'],
              'compP', f"{r['comp_p']:.3g}", 'z_comp', round(r['z_comp'], 2),
              'S1indep', r['supplement_t2d_independent'])
    else:
        print(' ', r['gene'], r['rsid'], r['status'], 'S1indep', r.get('supplement_t2d_independent'))
json.dump(out, open(f'{D}/R16_component_lookup.json', 'w'), indent=1)
