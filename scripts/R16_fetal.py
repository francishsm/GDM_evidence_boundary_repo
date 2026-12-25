"""R16: Lead-level fetal-effect EGG birth weight (Warrington 2019) lookup, compared with
maternal-effect results from R14. Distinguishes intrauterine maternal genotype effects from
fetal genome effects at 11 Chinese-discovery GDM leads. Incremental application; prior art:
Warrington 2019, deCODE/Steinthorsdottir 2021, GWAS-by-subtraction (Genome Med 2026)."""
import gzip, json, os
from scipy import stats
D16 = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r16'
D14 = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r14'
REPO = '/workspace/GDM_evidence_boundary_repo'
leads = json.load(open(f'{REPO}/results/R12_gendip_replication.json'))['leads']
mat = json.load(open(f'{D14}/R14_egg_cross_trait.json'))['datasets']['EGG_maternal_birthweight_2019']['rows']
mat_by_rs = {r['rsid']: r for r in mat}

rsids = {l['rsid'] for l in leads}
found = {}
with gzip.open(f'{D14}/egg_fetal_bw_2019.txt.gz', 'rt') as f:
    h = f.readline().split()
    ix = {c.strip(): i for i, c in enumerate(h)}
    for line in f:
        p = line.rstrip().split()
        if p[ix['RSID']] in rsids:
            found[p[ix['RSID']]] = dict(chr=p[ix['chr']], pos=int(p[ix['pos']]),
                ea=p[ix['ea']].upper(), nea=p[ix['nea']].upper(),
                beta=float(p[ix['beta']]), se=float(p[ix['se']]), p=float(p[ix['p']]),
                n=int(p[ix['n_ownBW']]))
print('fetal hits', len(found), '/', len(rsids), flush=True)

rows = []
for l in leads:
    disc = l['discovery']
    e = found.get(l['rsid'])
    if not e:
        rows.append(dict(gene=l['gene'], rsid=l['rsid'], status='NOT_FOUND'))
        continue
    ea, oa = disc['ea'].upper(), disc['oa'].upper()
    sign = 1 if e['ea'] == ea else (-1 if e['ea'] == oa else None)
    if sign is None:
        rows.append(dict(gene=l['gene'], rsid=l['rsid'], status='ALLELE_MISMATCH'))
        continue
    ba = sign * e['beta']
    rows.append(dict(gene=l['gene'], rsid=l['rsid'], status='OK', sign=sign,
        disc_beta=disc['beta'], disc_se=disc['se'], disc_p=disc['p'],
        fetal_ea=e['ea'], fetal_beta=e['beta'], fetal_se=e['se'], fetal_p=e['p'],
        fetal_n=e['n'], beta_aligned=ba, same_direction=(ba * disc['beta'] > 0),
        nominal=(e['p'] < 0.05), z_disc=disc['beta'] / disc['se'], z_fetal=ba / e['se']))

ok = [r for r in rows if r['status'] == 'OK']
ndir = sum(r['same_direction'] for r in ok)
nnom = sum(r['nominal'] for r in ok)
bd = stats.binomtest(ndir, len(ok), 0.5, alternative='two-sided').pvalue
bn = stats.binomtest(nnom, len(ok), 0.05, alternative='greater').pvalue
zds = [r['z_disc'] for r in ok]
zf = [r['z_fetal'] for r in ok]
rho_f = stats.spearmanr(zds, zf)
# maternal comparison
mok = [r for r in mat if r.get('status') == 'OK']
rho_m = stats.spearmanr([r['z_disc'] for r in mok], [r['z_egg'] for r in mok])
# paired |z| comparison maternal vs fetal (leads present in both)
paired = [(mat_by_rs[r['rsid']]['z_egg'], r['z_fetal']) for r in ok
          if r['rsid'] in mat_by_rs and mat_by_rs[r['rsid']].get('status') == 'OK']
wil = stats.wilcoxon([abs(a) for a, b in paired], [abs(b) for a, b in paired]) if paired else None
summary = dict(n_total=len(leads), n_ok=len(ok), n_same_direction=ndir,
               direction_binom_p=bd, n_nominal=nnom, nominal_binom_p=bn,
               spearman_rho_fetal=rho_f.statistic, spearman_p_fetal=rho_f.pvalue,
               n_mat_ok=len(mok), spearman_rho_maternal=rho_m.statistic, spearman_p_maternal=rho_m.pvalue,
               n_paired=len(paired), wilcoxon_absz_p=(wil.pvalue if wil else None))
out = dict(
    method='Lead-level allele-aware lookup in independent EGG fetal-effect birth weight GWAS '
            '(Warrington 2019, GRCh37); sign alignment onto Gu2025 discovery effect allele; '
            'comparison with maternal-effect GWAS (R14) is descriptive concordance, NOT causal '
            'inference and NOT independent GDM replication. Prior art: Warrington 2019, '
            'Steinthorsdottir 2021 (deCODE), GWAS-by-subtraction Genome Med 2026.',
    source='https://egg-consortium.org/BW5/Fetal_Effect_European_meta_NG2019.txt.gz (370 MB, n_ownBW 216611-190387)',
    summary=summary, rows=rows)
print(json.dumps(summary, indent=1))
for r in rows:
    if r['status'] == 'OK':
        print(' ', r['gene'], r['rsid'], 'dir', r['same_direction'], 'nom', r['nominal'],
              'P', f"{r['fetal_p']:.3g}", 'z_fetal', round(r['z_fetal'], 2), 'z_mat', round(mat_by_rs[r['rsid']]['z_egg'], 2) if mat_by_rs[r['rsid']].get('status') == 'OK' else 'NA')
    else:
        print(' ', r['gene'], r['rsid'], r['status'])
json.dump(out, open(f'{D16}/R16_fetal_vs_maternal.json', 'w'), indent=1)
