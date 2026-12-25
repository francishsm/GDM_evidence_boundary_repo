import json, os
from scipy import stats
import openpyxl

D = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(os.path.dirname(D), 'results')

def load_sheet(path, hdr=1):
    wb = openpyxl.load_workbook(path, read_only=True)
    ws = wb.worksheets[0]
    rows = list(ws.iter_rows(values_only=True))
    cols = [c for c in rows[hdr]]
    out = [dict(zip(cols, r)) for r in rows[hdr+1:]]
    return out

S5 = load_sheet('/tmp/choi_mmc5.xlsx')   # significant cis-eQTL (all, n=2704)
S6 = load_sheet('/tmp/choi_mmc6.xlsx')   # significant independent cis-eQTL
S7 = load_sheet('/tmp/choi_mmc7.xlsx')   # 108 novel putative causal variants

def parse_vid(vid):
    p = vid.split('_')
    return p[0][3:], int(p[1]), p[2], p[3]  # chrom,pos,ref,alt

# lead gene -> ENSG（权威映射：Ensembl REST lookup/symbol，2026-12-22）
en2sym = json.load(open(os.path.join(R, 'R14_ensg_symbols.json')))
sym2en = json.load(open('/tmp/R17_lead_ensg.json'))
leads = json.load(open(os.path.join(R, 'R12_gendip_replication.json')))['leads']

# index S5/S6 by gene
by_gene5, by_gene6 = {}, {}
for r in S5:
    by_gene5.setdefault(r['gene_id'], []).append(r)
for r in S6:
    by_gene6.setdefault(r['gene_id'], []).append(r)

# S7 by gene symbol
s7_by_sym = {}
for r in S7:
    s7_by_sym.setdefault(r['Gene_symbol'], []).append(r)

rows = []
for l in leads:
    sym, rs = l['gene'], l['rsid']
    lpos = int(l['pos']); chrom = str(l['chr'])
    en = sym2en.get(sym)
    rec = dict(gene=sym, rsid=rs, chrom=chrom, pos=lpos, ensg=en)
    # (a) eGene status in East Asian placenta
    rec['is_placenta_eGene'] = en in by_gene5
    rec['is_independent_eGene'] = en in by_gene6
    if en in by_gene5:
        g5 = by_gene5[en]
        best = min(g5, key=lambda r: r['pval_nominal'])
        c, p_, ref, alt = parse_vid(best['variant_id'])
        rec['best_eqtl'] = dict(variant_id=best['variant_id'], tss_distance=best['tss_distance'],
                                pval_nominal=best['pval_nominal'], qval=best['qval'],
                                slope=best['slope'], slope_se=best['slope_se'],
                                n_sig_variants=len(g5),
                                dist_to_lead_bp=abs(p_-lpos) if c==chrom else None)
        ea = l['discovery']['ea'].upper(); oa = l['discovery']['oa'].upper()
        if c==chrom and ea==alt.upper(): sign=1
        elif c==chrom and ea==ref.upper(): sign=-1
        else: sign=None
        rec['best_eqtl']['lead_allele_aligned'] = sign
        if sign is not None:
            rec['best_eqtl']['aligned_effect_on_expr'] = sign*best['slope']
    # (b) any S5 variant within 250 kb of lead position for ANY gene (locus-level)
    loc = []
    for r in S5:
        c, p_, ref, alt = parse_vid(r['variant_id'])
        if c==chrom and abs(p_-lpos) <= 250000:
            loc.append(dict(variant_id=r['variant_id'], gene_id=r['gene_id'],
                            dist=abs(p_-lpos), pval_nominal=r['pval_nominal'], qval=r['qval']))
    rec['locus_250kb_sig_eqtl_n'] = len(loc)
    rec['locus_250kb_top'] = sorted(loc, key=lambda x: x['pval_nominal'])[:3] if loc else []
    # (c) S7 novel putative causal variants near lead / in gene
    if sym in s7_by_sym:
        rec['novel_variants_in_gene'] = [dict(rsid=str(r.get('rsID')), pos_hg38=r.get('variant position(hg38)'),
                                              pip=r.get('posterior inclusion prob'),
                                              pval=r.get('p-value')) for r in s7_by_sym[sym]]
    rows.append(rec)

# enrichment: 11 lead genes vs 2703 eGenes over protein-coding background
n_lead = len(rows)
k = sum(1 for r in rows if r['is_placenta_eGene'])
n_eGenes = len(set(r['gene_id'] for r in S5))
bg_p = 2703/19500
enr = dict(k_lead_genes_placenta_eGene=k, n_leads=n_lead, n_placenta_eGenes=n_eGenes,
           background_p=bg_p,
           binom_p_vs_background=float(stats.binomtest(k, n_lead, bg_p, alternative='greater').pvalue))
# nominal-lookup summary
k_nom = sum(1 for r in rows if r.get('best_eqtl'))
out = dict(source='Choi et al., HGG Advances 2024 (PMID 38310352), Tables S5/S6/S7, East Asian placenta eQTL (n=102), '
                 'significant cis-eQTL q<0.05; supplementary files from Elsevier CDN direct links (1-s2.0-S2666247724000150-mmc5/6/7.xlsx); '
                 'positions GRCh38; lead alignment: discovery effect allele vs variant ref/alt in variant_id. '
                 'All comparisons are descriptive lead-level external-validity lookups, NOT causal inference and NOT independent GDM replication.',
           method_note='lookups are exact: (a) lead gene among significant placenta eGenes (b) best cis-eQTL per lead gene '
                       'with distance to lead variant and allele-aligned effect direction (c) any significant eQTL within 250 kb of lead (d) S7 novel variants per gene',
           enrichment=enr,
           n_lead_genes_with_sig_cis_eqtl=k_nom,
           leads=rows)
json.dump(out, open(os.path.join(R, 'R17_placenta_eqtl.json'), 'w'), indent=1)
print('eGene k/n =', k, '/', n_lead, 'binom P =', enr['binom_p_vs_background'])
for r in rows:
    be = r.get('best_eqtl')
    print(r['gene'], r['rsid'], 'eGene' if r['is_placenta_eGene'] else '-',
          ('best p=%.3g q=%.3g dist=%s n=%d aligned=%s' % (be['pval_nominal'], be['qval'], be['dist_to_lead_bp'], be['n_sig_variants'], be['lead_allele_aligned'])) if be else '',
          'locus250kb=%d' % r['locus_250kb_sig_eqtl_n'],
          ('S7novel=%d' % len(r['novel_variants_in_gene'])) if r.get('novel_variants_in_gene') else '')
