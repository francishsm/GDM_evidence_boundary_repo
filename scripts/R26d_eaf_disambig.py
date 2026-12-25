#!/usr/bin/env python3
"""R26d: 歧义型变异 (A/T, C/G) 的 EAF 补扫, 用于链向判定."""
import gzip, csv, json, sys

R = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r26'
FILES = [('GCST90861011.tsv.gz', 'FG'), ('GCST90861012.tsv.gz', '1hG'),
         ('GCST90861013.tsv.gz', '2hG'), ('GCST90861014.tsv.gz', 'HbA1c')]
TARGETS = {'rs4148646', 'rs10487796', 'rs9348441'}
out = {}
for fn, lab in FILES:
    hits = {}
    with gzip.open(f'{R}/{fn}', 'rt') as f:
        rd = csv.reader(f, delimiter='\t')
        hdr = next(rd)
        i = {h: k for k, h in enumerate(hdr)}
        for row in rd:
            rs = row[i['rs_id']].strip()
            if rs in TARGETS and rs not in hits:
                hits[rs] = {'EA': row[i['effect_allele']], 'OA': row[i['other_allele']],
                            'EAF': row[i['effect_allele_frequency']], 'n': row[i['n']]}
        # 继续扫完以防多行
    out[lab] = hits
    print(lab, hits, flush=True)
json.dump(out, open('/workspace/GDM_evidence_boundary_repo/results/R26_ambiguous_eaf.json', 'w'), indent=1)
print('saved')
