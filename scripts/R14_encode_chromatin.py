import gzip, json, glob, os
D = os.path.dirname(os.path.abspath(__file__))
LEADS = json.load(open('/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r13/R13_lead_hg38.json'))
L = []
for r in LEADS:
    hg = r['hg38'].get('EAS') or r['hg38'].get('EUR')
    if hg:
        L.append((r['gene'], r['rsid'], str(hg['chrom']).replace('chr', ''), int(hg['pos'])))

MARKS = ['H3K27ac_1', 'H3K27ac_2', 'H3K4me3_1', 'H3K4me3_2',
         'H3K27me3', 'H3K36me3', 'CTCF_1', 'CTCF_2']
peaks = {}
for m in MARKS:
    fs = glob.glob(f'{D}/{m}_*.gz')
    if not fs:
        continue
    p = fs[0]
    d = {}
    op = gzip.open if p.endswith('.gz') else open
    with op(p, 'rt') as f:
        for line in f:
            if line.startswith('#') or line.startswith('track') or line.startswith('browser'):
                continue
            q = line.rstrip('\n').split('\t')
            if len(q) < 3:
                continue
            ch = q[0].replace('chr', '')
            try:
                s, e = int(q[1]), int(q[2])
            except ValueError:
                continue
            d.setdefault(ch, []).append((s, e))
    for ch in d:
        d[ch].sort()
    peaks[m] = d
    print('loaded', m, sum(len(v) for v in d.values()), flush=True)

def nearest(intervals, pos):
    best = None
    lo, hi = 0, len(intervals) - 1
    # scan nearby by bisect on start
    import bisect
    starts = [x[0] for x in intervals]
    i = bisect.bisect_right(starts, pos)
    for j in range(max(0, i - 6), min(len(intervals), i + 3)):
        s, e = intervals[j]
        dist = 0 if s <= pos <= e else (s - pos if pos < s else pos - e)
        if best is None or dist < best[0]:
            best = (dist, s, e)
    return best

out = {'n_leads_evaluated': len(L), 'marks': {m: sum(len(v) for v in peaks[m].values()) for m in peaks}, 'leads': []}
for g, rs, ch, pos in L:
    row = dict(gene=g, rsid=rs, chr=ch, pos=pos, marks={})
    for m, d in peaks.items():
        iv = d.get(ch, [])
        b = nearest(iv, pos) if iv else None
        row['marks'][m] = dict(dist=b[0], start=b[1], end=b[2]) if b else None
    # Hi-C loops extended window +-25 kb
    loops = []
    with gzip.open(f'{D}/placenta_hic_loops.bedpe.gz', 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            c1, s1, e1 = p[0].replace('chr', ''), int(p[1]), int(p[2])
            c2, s2, e2 = p[3].replace('chr', ''), int(p[4]), int(p[5])
            fdr = min(float(x) for x in p[16:20])
            if c1 == ch and s1 - 25000 <= pos <= e1 + 25000:
                loops.append(dict(side='a', other=c2, s=s2, e=e2, obs=float(p[12]), fdr=fdr))
            elif c2 == ch and s2 - 25000 <= pos <= e2 + 25000:
                loops.append(dict(side='b', other=c1, s=s1, e=e1, obs=float(p[12]), fdr=fdr))
    row['hic_loops_25kb'] = loops
    out['leads'].append(row)
    act = [m for m in ['H3K27ac_1', 'H3K27ac_2', 'H3K4me3_1', 'H3K4me3_2'] if row['marks'].get(m) and row['marks'][m]['dist'] <= 2000]
    print(g, rs, 'active_marks_2kb', act, 'hic25kb', len(loops), flush=True)
json.dump(out, open(f'{D}/R14_encode_chromatin.json', 'w'), indent=1)
