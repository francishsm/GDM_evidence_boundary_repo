#!/usr/bin/env python3
"""R27e: 胎盘 eQTL (Zenodo 10243341, 102 EAS placenta) lead 级扫描.
支持两种定位方式: rs_id 列匹配 或 chr:pos 匹配 (视文件表头而定)."""
import gzip, csv, json, sys, io

F = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r26/placenta_eas_eqtl.txt.gz'
OUT = '/workspace/GDM_evidence_boundary_repo/results/R27_placenta_eqtl_leads.json'

LEADS = ['rs10758593','rs2233580','rs35859536','rs4148646','rs10466351','rs10487796',
         'rs9348441','rs2882298','rs6113722','rs10795945','rs149336329']
# CS 变异 (GRCh38 坐标, GLIS3 区域坐标构建版不变; CDKAL1 区域需 pos37)
CS37 = json.load(open('/tmp/r24/cs_snps.json')) if __import__('os').path.exists('/tmp/r24/cs_snps.json') else {}

# 位置集 (备用, 若无 rs 列)
import os
POS38 = {}
if os.path.exists('/tmp/r24/cs_snps38.json'):
    d38 = json.load(open('/tmp/r24/cs_snps38.json'))
    for rs, info in d38.items():
        POS38[info['pos38']] = rs

targets_rs = set(LEADS)
hits = {}
hdr_found = False
with gzip.open(F, 'rt') as f:
    first = True
    for ln in f:
        if first:
            first = False
            hdr = ln.rstrip('\n').split('\t')
            print('HEADER:', hdr[:15])
            print('ncols:', len(hdr))
            # 找 rs 列
            i_rs = None
            for k, h in enumerate(hdr):
                if 'snp' in h.lower() or 'rs_id' in h.lower() or h.lower() == 'rsid' or 'variant' in h.lower():
                    i_rs = k; break
            print('rs col:', i_rs)
            continue
        p = ln.rstrip('\n').split('\t')
        if i_rs is not None:
            rs = p[i_rs]
            if rs in targets_rs and rs not in hits:
                hits[rs] = dict(zip(hdr, p))
                print('HIT', rs, {h: p[k] for k, h in enumerate(hdr) if k < 12})
                if len(hits) == len(targets_rs):
                    break
print('total leads found:', len(hits))
json.dump({'header': hdr, 'n_leads_found': len(hits), 'hits': hits}, open(OUT, 'w'), indent=1)
print('saved', OUT)
