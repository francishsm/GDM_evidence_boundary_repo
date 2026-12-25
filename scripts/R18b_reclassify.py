"""R18b: Build-corrected re-classification of the 11 Gu2025 leads.

R16 bug: lead positions are GRCh38 (R12/GenDiP) while Zhou MOESM1 tables
(S1/S3/S4/S5) are GRCh37 (e.g. PCSK1 lead rs2882298 GRCh38 96,391,471 vs
S3 lead rs13167145 GRCh37 95,711,140 = 680 kb build offset), so the <=100 kb
proximity rule misclassified loci. Here: liftOver GRCh38->GRCh37, recompute
proximity vs S3/S4 (T2D-independent discovery leads) and S5 (T2D-dependent
leads), plus exact-rsID checks vs S1; cross-check with nominal P from the
full discovery Non_T2D component file (R18_component_nominal_verify.json).
"""
import json, os
from pyliftover import LiftOver

REPO = '/workspace/GDM_evidence_boundary_repo'
ART = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r16'
import openpyxl
wb = openpyxl.load_workbook(os.path.join(ART, 'MOESM1.xlsx'), read_only=True)

leads = json.load(open(os.path.join(REPO, 'results/R12_gendip_replication.json')))['leads']
nom = {v['gene']: v for v in json.load(open(os.path.join(REPO, 'results/R18_component_nominal_verify.json')))['leads_nominal'].values()}

lo = LiftOver('/tmp/hg38ToHg19.over.chain.gz')

s1 = {}
for r in wb['Table S1'].iter_rows(min_row=2, values_only=True):
    try:
        if r[0]: s1[str(r[0])] = dict(locus=r[1], pos37=int(r[4]), beta=r[8], se=r[9], p=float(r[10]))
    except (ValueError, TypeError): continue
s34 = []
for name in ('Table S3', 'Table S4'):
    for r in wb[name].iter_rows(min_row=2, values_only=True):
        try:
            if r and r[2]: s34.append(dict(table=name, rs=str(r[2]), chr=str(r[3]), pos37=int(r[4]), p=float(r[5])))
        except (ValueError, TypeError): continue
s5 = []
for r in wb['Table S5'].iter_rows(min_row=3, values_only=True):
    try:
        if r[0]: s5.append(dict(rs=str(r[0]), chr=str(r[4]), pos37=int(r[5]), p=float(r[11])))
    except (ValueError, TypeError): continue

GWS = 5e-8
out = dict(
    source='Build-corrected reclassification; GRCh38->GRCh37 via UCSC hg38ToHg19 chain; Zhou S et al., Genome Med 2026 MOESM1 (GRCh37) + Zenodo 19532939 full discovery Non_T2D component file',
    bug_fixed='R16 proximity used GRCh38 lead coordinates against GRCh37 tables (up to ~680 kb offset on chr5), misclassifying at least PCSK1',
    leads=[])
for l in leads:
    g, rs, chr38, pos38 = l['gene'], l['rsid'], str(l['chr']), int(l['pos'])
    conv = lo.convert_coordinate('chr' + chr38, pos38)
    pos37 = conv[0][1] if conv else None
    rec = dict(gene=g, rsid=rs, chr=chr38, pos38=pos38, pos37=pos37,
               nominal_discovery_nonT2D=dict(beta=nom[g]['beta'], p=nom[g]['pval']) if g in nom else None)
    # exact S1
    rec['s1_exact'] = s1.get(rs)
    # proximity to S3/S4 (independent) and S5 (dependent)
    d34 = min(({'d': abs(pos37 - s['pos37']), **s} for s in s34 if s['chr'] == chr38), key=lambda x: x['d'], default=None)
    d5 = min(({'d': abs(pos37 - s['pos37']), **s} for s in s5 if s['chr'] == chr38), key=lambda x: x['d'], default=None)
    rec['nearest_independent_lead'] = d34
    rec['nearest_dependent_lead'] = d5
    indep = d34 and d34['d'] <= 100000
    dep = d5 and d5['d'] <= 100000
    gws_nominal = rec['nominal_discovery_nonT2D'] and rec['nominal_discovery_nonT2D']['p'] < GWS
    if indep: cat = 'T2D-independent (pregnancy-specific) component locus'
    elif dep: cat = 'T2D-dependent component locus'
    elif gws_nominal: cat = 'nominal GWS in discovery component but not an S3/S4/S5 lead locus'
    else: cat = 'not a component GWS locus'
    rec['classification_fixed'] = cat
    out['leads'].append(rec)
    nmp = rec['nominal_discovery_nonT2D']['p'] if rec['nominal_discovery_nonT2D'] else None
    print(f"{g:8s} {rs:12s} pos37={pos37} indep_d={d34['d'] if d34 else None} ({d34['rs'] if d34 else ''}) dep_d={d5['d'] if d5 else None} nomP={nmp} -> {cat}")

n_ind = sum(1 for r in out['leads'] if 'independent' in r['classification_fixed'])
n_dep = sum(1 for r in out['leads'] if 'dependent' in r['classification_fixed'])
n_none = sum(1 for r in out['leads'] if 'not a component' in r['classification_fixed'])
out['summary'] = dict(T2D_independent=n_ind, T2D_dependent=n_dep, neither=n_none, n_leads=len(out['leads']))
json.dump(out, open(os.path.join(REPO, 'results/R18_classification_fixed.json'), 'w'), indent=1)
print('summary', out['summary'])
