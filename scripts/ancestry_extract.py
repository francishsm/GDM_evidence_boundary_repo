#!/usr/bin/env python3
"""Extract lead-variant effects from multiple ancestry-specific GDM GWAS (GWAS Catalog harmonised)."""
import json, urllib.request, ssl, pysam, time

ctx = ssl.create_default_context(); ctx.check_hostname=False; ctx.verify_mode=ssl.CERT_NONE

lead_info = json.load(open('lead_info.json'))
leads = {}
for g, r in lead_info.items():
    leads[g] = dict(chrom=str(r['chrom']), pos=int(r['pos']), rsid=r['rsid'],
                    ea=r['ref'], oa=r['alt'], beta=float(r['beta']), se=float(r['se']),
                    gwas_p=float(r['pvalue']))

# studies with full summary stats and distinct ancestry
studies = {
 'GCST90566419': dict(anc='East Asian (China, discovery)', cases=12024, n=79869),
 'GCST90837243': dict(anc='East Asian (China)', cases=11670, n=77566),
 'GCST90297786': dict(anc='East Asian (China)', cases=3317, n=22882),
 'GCST90841456': dict(anc='East Asian (multi-country)', cases=4346, n=27632),
 'GCST90841457': dict(anc='European (multi-country)', cases=29640, n=766250),
 'GCST90841466': dict(anc='European (multi-country)', cases=1484, n=84089),
 'GCST90296696': dict(anc='European (Finland)', cases=12332, n=143441),
 'GCST90727296': dict(anc='South Asian (UK)', cases=3971, n=44026),
 'GCST90239750': dict(anc='African American / multi', cases=91, n=3851),
 'GCST90861010': dict(anc='European+EastAsian+Hispanic meta', cases=29640, n=0),
}

COMP = {'A':'T','T':'A','C':'G','G':'C'}
def harmonize(ea_d, oa_d, ea_t, oa_t, beta_t):
    """Return beta oriented to ea_d, or None if not harmonisable."""
    if ea_t == ea_d and oa_t == oa_d:
        return beta_t, 'direct'
    if ea_t == oa_d and oa_t == ea_d:
        return -beta_t, 'flipped'
    # complementary representations
    if COMP.get(ea_t) == ea_d and COMP.get(oa_t) == oa_d:
        return beta_t, 'complement-direct'
    if COMP.get(ea_t) == oa_d and COMP.get(oa_t) == ea_d:
        return -beta_t, 'complement-flipped'
    return None, 'unharmonisable'

out = {}
for gcst, meta in studies.items():
    grp = gcst[:9] + '001-' + gcst[:9]  # build 1000-block folder
    # determine folder by known blocks
    num = int(gcst[4:])
    block_lo = (num//1000)*1000 + 1
    block_hi = block_lo + 999
    folder = f'GCST{block_lo:08d}-GCST{block_hi:08d}'
    url = f'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{folder}/{gcst}/harmonised/{gcst}.h.tsv.gz'
    out[gcst] = dict(meta=meta, url=url, rows={}, error=None)
    try:
        tb = pysam.TabixFile(url)
    except Exception as e:
        out[gcst]['error'] = f'tabix open: {str(e)[:120]}'
        print(gcst, 'OPEN ERR', str(e)[:100], flush=True)
        continue
    for g, L in leads.items():
        hit = None
        # fetch by position ±100bp
        try:
            rows = list(tb.fetch(L['chrom'], L['pos']-100, L['pos']+100))
        except Exception as e:
            out[gcst]['rows'][g] = dict(found=False, note=f'fetch err {str(e)[:60]}')
            continue
        for line in rows:
            x = line.split('\t')
            rsid = x[8] if len(x) > 8 else ''
            pos = int(x[1]); ea = x[2]; oa = x[3]
            beta = float(x[4]); se = float(x[5]); eaf = float(x[6]); p = float(x[7])
            # match by rsID preferred, else exact position
            if rsid == L['rsid'] or pos == L['pos']:
                hit = dict(rsid=rsid, pos=pos, ea=ea, oa=oa, beta=beta, se=se, eaf=eaf, p=p)
                break
        if hit is None:
            out[gcst]['rows'][g] = dict(found=False)
            continue
        ba, how = harmonize(L['ea'], L['oa'], hit['ea'], hit['oa'], hit['beta'])
        out[gcst]['rows'][g] = dict(found=True, rsid=hit['rsid'], pos=hit['pos'],
            ea=hit['ea'], oa=hit['oa'], beta_raw=hit['beta'], beta_aligned=ba,
            se=hit['se'], eaf=hit['eaf'], p=hit['p'], how=how,
            match_exact_rsid=(hit['rsid']==L['rsid']))
    tb.close()
    nfound = sum(1 for g in out[gcst]['rows'] if out[gcst]['rows'][g].get('found'))
    print(gcst, meta['anc'][:30], 'found', nfound, '/', len(leads), flush=True)

json.dump(out, open('ancestry_extract.json','w'), indent=1)
print('DONE', flush=True)
