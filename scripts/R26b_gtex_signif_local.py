#!/usr/bin/env python3
"""R26b: GTEx v8 signif eQTL 本地全组织扫描 (official tar, 绕开故障 portal API)."""
import json, glob, gzip, os, re

CS = json.load(open('/tmp/r24/cs_snps38.json'))
QDIR = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r26/GTEx_Analysis_v8_eQTL'
# 全部 vids -> set
vid_all = set()
for rs, info in CS.items():
    vid_all.update(info['vids'])
vid_by_gene = {}
for rs, info in CS.items():
    for v in info['vids']:
        vid_by_gene.setdefault(v, []).append(rs)

results = {}
for f in sorted(glob.glob(os.path.join(QDIR, '*.signif_variant_gene_pairs.txt.gz'))):
    tissue = os.path.basename(f).split('.v8.')[0]
    hits = []
    with gzip.open(f, 'rt') as fh:
        hdr = fh.readline()
        for ln in fh:
            vid = ln.split('\t', 1)[0]
            if vid in vid_all:
                hits.append(ln.strip().split('\t'))
    if hits:
        results[tissue] = hits
    print(tissue, 'signif rows scanned, hits:', len(hits), flush=True)

# 结构化输出
out = {'source': 'GTEx v8 official single-tissue cis-eQTL significant pairs (GTEx_Analysis_v8_eQTL.tar, all 49 tissues, local scan; portal API was in intermittent failure)',
       'note': 'variant_id matched exactly against GTEx b38 variant_id format (chr_pos_ref_alt_b38); only significant (FDR<0.05 per-tissue eQTL) pairs are in these files - non-significant cis associations are not searchable here',
       'cs_variant_map': {rs: info['vids'] for rs, info in CS.items()},
       'tissue_hits': {}}
for tissue, rows in results.items():
    parsed = []
    for r in rows:
        parsed.append({'variantId': r[0], 'gencodeId': r[1], 'geneSymbol': r[2] if len(r) > 2 else '',
                       'pValue': float(r[6]) if len(r) > 6 else None, 'nes': float(r[5]) if len(r) > 5 else None,
                       'rs_covers': vid_by_gene.get(r[0], [])})
    out['tissue_hits'][tissue] = parsed
    for p in parsed:
        print('  HIT:', tissue, p['variantId'], p['geneSymbol'], 'P=', p['pValue'], 'NES=', p['nes'], 'covers', p['rs_covers'], flush=True)
json.dump(out, open('/workspace/GDM_evidence_boundary_repo/results/R26_gtex_signif_local.json', 'w'), indent=1)
print('saved R26_gtex_signif_local.json')
