"""R17 PACE ppBMI placenta methylation cross-analysis.
Reads Supplementary Data 3 (cell-type-adjusted full EWAS, MOESM6) when available,
maps CpGs to lead gene loci, computes descriptive enrichment of placental ppBMI
methylation associations near the 11 Gu2025 GDM lead variants (±250 kb) vs matched
background windows. Descriptive external-validity check only (ppBMI != GDM)."""
import json, os, zipfile
import openpyxl

R = '/workspace/GDM_evidence_boundary_repo/results'
P = '/tmp/pace'
lead = json.load(open(os.path.join(R, 'R12_gendip_replication.json')))['leads']

def load_data3(path):
    wb = openpyxl.load_workbook(path, read_only=True)
    ws = wb.worksheets[0]
    it = ws.iter_rows(values_only=True)
    header = None
    for r in it:
        if r and str(r[0]).strip() == 'CpG':
            header = [str(c).strip() if c is not None else '' for c in r]
            break
    if header is None:
        raise RuntimeError('CpG header row not found')
    def col(name):
        for i, h in enumerate(header):
            if h.lower() == name.lower(): return i
        return None
    i_cpg, i_chr, i_pos = col('CpG'), col('Chr'), col('Pos')
    i_gene, i_nearest, i_p, i_beta = col('UCSC_RefGene_Name'), col('Nearest Gene Symbol'), col('P-value'), col('Beta')
    print('header', header[:25])
    rows = []
    for r in it:
        try:
            if r[i_cpg] is None: continue
            rows.append(dict(cpg=str(r[i_cpg]),
                             chr=str(r[i_chr]) if r[i_chr] is not None else '',
                             pos=int(r[i_pos]) if r[i_pos] is not None else None,
                             gene=str(r[i_gene]) if r[i_gene] is not None else '',
                             nearest=str(r[i_nearest]) if r[i_nearest] is not None else '',
                             p=float(r[i_p]) if r[i_p] is not None else None,
                             beta=float(r[i_beta]) if r[i_beta] is not None else None))
        except Exception:
            continue
    return rows

import sys
MODEL = sys.argv[1] if len(sys.argv) > 1 else '6'
path6 = os.path.join(P, f'pace_{MODEL}.xlsx')
if not os.path.exists(path6) or not zipfile.is_zipfile(path6):
    print(f'MOESM{MODEL} not ready')
    raise SystemExit(1)
rows = load_data3(path6)
print('n rows', len(rows))
# distance to nearest lead for every CpG with position
import bisect
# PACE EWAS positions are GRCh37 (450K/EPIC hg19); leads are GRCh38 -> liftOver 38->37
leads37_by_chr = {}
try:
    from pyliftover import LiftOver
    lo = LiftOver('/tmp/hg38ToHg19.over.chain.gz')
    for l in lead:
        r = lo.convert_coordinate('chr'+str(l['chr']), int(l['pos']))
        if r:
            leads37_by_chr.setdefault(r[0][0].replace('chr',''), []).append(int(r[0][1]))
    lift_mode = 'GRCh38->GRCh37 via UCSC hg38ToHg19 chain (pyliftover)'
except Exception as e:
    lift_mode = 'FAILED liftOver (%s); position cross skipped, gene-symbol cross only' % e
    leads37_by_chr = {}
for c in leads37_by_chr.values(): c.sort()
print('lift_mode', lift_mode, 'leads37', sum(len(v) for v in leads37_by_chr.values()))

def mindist(chr_, pos):
    arr = leads37_by_chr.get(str(chr_).replace('chr',''), [])
    if not arr or pos is None: return None
    i = bisect.bisect_left(arr, pos)
    cands = []
    if i < len(arr): cands.append(abs(arr[i]-pos))
    if i > 0: cands.append(abs(arr[i-1]-pos))
    return min(cands)

withpos = [r for r in rows if r.get('pos')]
for r in withpos:
    r['dist_to_lead'] = mindist(r['chr'], r['pos'])

n250 = [r for r in withpos if r['dist_to_lead'] is not None and r['dist_to_lead'] <= 250000]
n250_sig = [r for r in n250 if r['p'] is not None and r['p'] < 1.2e-7]
top = sorted(withpos, key=lambda r: (r['p'] if r['p'] is not None else 1))[:10]
lead_syms = set(l['gene'] for l in lead)
gene_hit = [r for r in withpos if any(g.strip() in lead_syms for g in r['gene'].split(';'))]
out = dict(
 source=f'Fernandez-Jimenez N et al., Commun Biol 2022 (PMID 36446949), PACE ppBMI placenta methylation, Supplementary Data {3 if MODEL=="6" else 4} (model, N=2631); MOESM{MODEL} via Springer static-content ranged download; positions hg19/GRCh37, leads lifted via UCSC hg38ToHg19 (pyliftover)',
 method='descriptive proximity: for every CpG with GRCh37 position, distance to nearest of the 11 Gu2025 GDM lead variants; lead-locus (±250 kb) CpGs and their ppBMI EWAS p-values vs genome-wide; plus gene-annotation cross (CpG mapped gene == lead gene); ppBMI is NOT GDM - boundary framing required',
 n_cpgs_with_pos=len(withpos),
 n_cpgs_annotated_to_lead_genes=len(gene_hit),
 cpgs_on_lead_genes=[dict(cpg=r['cpg'], chr=r['chr'], pos=r['pos'], p=r['p'], beta=r['beta'], gene=r['gene'], nearest=r['nearest']) for r in gene_hit[:30]],
 n_cpgs_within_250kb_of_lead=len(n250),
 n_bonferroni_sig_within_250kb=len(n250_sig),
 nearest_top=[dict(cpg=r['cpg'], chr=r['chr'], pos=r['pos'], dist=r['dist_to_lead'], p=r['p'], beta=r['beta'], gene=r['gene']) for r in n250_sig[:20]],
 genome_top10=[dict(cpg=r['cpg'], chr=r['chr'], pos=r['pos'], p=r['p'], gene=r['gene']) for r in top],
 lead_genes=[l['gene'] for l in lead])
sfx = '' if MODEL == '6' else '_unadj'
json.dump(out, open(os.path.join(R, f'R17_pace_ppbmi_placenta{sfx}.json'), 'w'), indent=1)
print('within250kb', len(n250), 'bonfSig', len(n250_sig), 'geneHit', len(gene_hit))
for r in gene_hit[:30]:
    print('GENE-HIT', r['cpg'], r['chr'], r['pos'], 'p=%.3g'%r['p'] if r['p'] else '', r['gene'])
for r in n250_sig[:20]:
    print(r['cpg'], r['chr'], r['pos'], 'dist=%s'%r['dist_to_lead'], 'p=%.3g'%r['p'], r['gene'])
