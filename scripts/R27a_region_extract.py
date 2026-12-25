#!/usr/bin/env python3
"""R27a: 提取四性状 GLIS3 区域 (chr9:3,790,000-4,800,000 GRCh38)."""
import gzip, csv, json, os

R26 = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r26'
R27 = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r27'
FILES = [('GCST90861011.tsv.gz', 'FG'), ('GCST90861012.tsv.gz', '1hG'),
         ('GCST90861013.tsv.gz', '2hG'), ('GCST90861014.tsv.gz', 'HbA1c')]
LO, HI = 3790000, 4800000

for fn, lab in FILES:
    out = f'{R27}/glis3_region_{lab}.tsv'
    n = 0
    with gzip.open(f'{R26}/{fn}', 'rt') as f, open(out, 'w') as w:
        rd = csv.reader(f, delimiter='\t')
        hdr = next(rd)
        i = {h: k for k, h in enumerate(hdr)}
        cols = ['rs_id', 'chromosome', 'base_pair_location', 'effect_allele', 'other_allele',
                'effect_allele_frequency', 'p_value', 'n', 'beta_0', 'se_0', 'beta_1', 'se_1',
                'beta_2', 'se_2', 'beta_3', 'se_3']
        w.write('\t'.join(cols) + '\n')
        for row in rd:
            try:
                p = int(row[i['base_pair_location']])
            except ValueError:
                continue
            if row[i['chromosome']] == '9' and LO <= p <= HI:
                w.write('\t'.join(row[i[c]] for c in cols) + '\n')
                n += 1
    print(lab, 'region rows:', n, flush=True)
print('done')
