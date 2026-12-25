import gzip, json, os, math
from collections import defaultdict

BASE = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
F = f'{BASE}/expansion/eas_placenta_eqtl.txt.gz'

lead = json.load(open(f'{BASE}/orthocoloc/lead_info.json'))
cross = json.load(open(f'{BASE}/expansion/cross_phenotype_mf_results.json'))
matrix = cross['matrix']  # rsid -> cells across GDM,FG,1hG,2hG

# gene symbol -> rsid
gene2rs = {g: v['rsid'] for g, v in lead.items()}
rs2gene = {v['rsid']: g for g, v in lead.items()}
lead_genes = set(gene2rs.keys())
lead_rsids = set(gene2rs.values())

# DINGO CHR/BP for lead SNPs
dingo = json.load(open(f'{BASE}/expansion/dingo_leads_raw.json'))
rs_pos = {}
for ph in dingo:
    for rs, rec in dingo[ph].items():
        rs_pos[rs] = (int(rec['CHR']), int(rec['BP']))
        break

print('scanning placenta eQTL file for lead genes...')
# per gene: strongest eQTL (max mlogp), lead SNP eQTL (if present), credible-set membership
best = {}                      # gene -> dict of top eQTL row
lead_snp_rows = {}             # rsid -> list of eQTL rows where this SNP is the variant
cis_by_gene = defaultdict(list)# gene -> [mlogp, PIP] for rows within ±1Mb lead
nlines = 0

with gzip.open(F, 'rt') as fh:
    header = fh.readline().rstrip('\n').split('\t')
    idx = {h: i for i, h in enumerate(header)}
    for line in fh:
        nlines += 1
        c = line.rstrip('\n').split('\t')
        if len(c) < len(header): continue
        sym = c[idx['gene_symbol']]
        if sym not in lead_genes: continue
        db = c[idx['dbSNP_RS']]
        try: mlogp = float(c[idx['mlogp']])
        except: mlogp = 0.0
        try: tss = float(c[idx['tss_distance']])
        except: tss = 1e9
        pip_raw = c[idx['PIP']]
        try: pip = float(pip_raw)
        except: pip = 0.0
        cred = c[idx['credible_set']]
        rec = {'gene':sym, 'variant':c[idx['variant_id']], 'db':db,
               'mlogp':mlogp, 'tss':tss, 'pip':pip,
               'in_credible': cred not in ('.','','NA','None')}
        # best eQTL for gene
        if sym not in best or mlogp > best[sym]['mlogp']:
            best[sym] = rec
        # lead SNP as eQTL variant
        if db in lead_rsids:
            lead_snp_rows.setdefault(db, []).append(rec)
        # cis window ±1Mb of lead SNP position
        if sym in gene2rs:
            rs = gene2rs[sym]
            if rs in rs_pos:
                chrom, bp = rs_pos[rs]
                vid = c[idx['variant_id']]
                if vid.startswith('chr' + str(chrom) + '_'):
                    try: vpos = int(vid.split('_')[1])
                    except: vpos = -1
                    if abs(vpos - bp) <= 1_000_000:
                        cis_by_gene[sym].append(rec)

print(f'total lines scanned: {nlines}')
print(f'lead genes with any eQTL row: {len(best)}/{len(lead_genes)}')

# attribution: maternal-dominant per gene from cross-phenotype matrix cells
def mat_attr(rs):
    cells = matrix.get(rs, {}).get('cells', [])
    m = sum(1 for c in cells if c == 'M')
    b = sum(1 for c in cells if c.startswith('B'))
    return m, b

rows = []
for g in sorted(lead_genes):
    rs = gene2rs[g]
    m, b = mat_attr(rs)
    bbest = best.get(g)
    leadrows = lead_snp_rows.get(rs, [])
    cis = cis_by_gene.get(g, [])
    strong_cis = sum(1 for r in cis if r['mlogp'] >= 5)  # p<=1e-5
    rows.append({
        'gene': g, 'rsid': rs,
        'maternal_dominant_phenotypes': m, 'bidirectional_phenotypes': b,
        'has_placenta_eqtl': bbest is not None,
        'best_eqtl_mlogp': round(bbest['mlogp'],2) if bbest else None,
        'best_eqtl_symbol': bbest['db'] if bbest else None,
        'lead_snp_is_eqtl': len(leadrows) > 0,
        'lead_snp_eqtl_mlogp': max([r['mlogp'] for r in leadrows], default=None),
        'n_cis_eqtl_p1e5': strong_cis,
    })

for r in rows:
    print(f"  {r['gene']:8s} M={r['maternal_dominant_phenotypes']} B={r['bidirectional_phenotypes']} "
          f"placenta_eQTL={'Y' if r['has_placenta_eqtl'] else 'N'} "
          f"best_mlogp={r['best_eqtl_mlogp']} leadSNP_eQTL={'Y' if r['lead_snp_is_eqtl'] else 'N'} "
          f"n_cis_p1e5={r['n_cis_eqtl_p1e5']}")

# summary: maternal-dominant vs other, placenta eQTL presence
mat_genes = [r for r in rows if r['maternal_dominant_phenotypes'] >= 2]
oth_genes = [r for r in rows if r['maternal_dominant_phenotypes'] < 2]
from scipy.stats import fisher_exact
a = sum(1 for r in mat_genes if r['lead_snp_is_eqtl']); b_ = len(mat_genes)-a
c = sum(1 for r in oth_genes if r['lead_snp_is_eqtl']); d_ = len(oth_genes)-c
odds, p = fisher_exact([[a,b_],[c,d_]])
print(f'\nMaternal-dominant (>=2 phen) n={len(mat_genes)}, lead-SNP-is-placenta-eQTL {a}/{len(mat_genes)}')
print(f'Other n={len(oth_genes)}, lead-SNP-is-placenta-eQTL {c}/{len(oth_genes)}')
print(f'Fisher OR={odds:.3f}, P={p:.3g}')

json.dump({'n_lines':nlines,'rows':rows,
           'maternal_dom':{'n':len(mat_genes),'lead_eqtl':a},
           'other':{'n':len(oth_genes),'lead_eqtl':c},
           'fisher_or':odds,'fisher_p':p},
          open(f'{BASE}/expansion/placenta_eqtl_results.json','w'), indent=1)
print('saved placenta_eqtl_results.json')
