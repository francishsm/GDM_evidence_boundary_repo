#!/usr/bin/env python3
"""R25a: CDKAL1/GLIS3 CS 变异等位特异性 JASPAR2024 基序扫描 (GRCh38 ±20bp)."""
import json, os, math, glob, urllib.request, time, sys

OUT = '/workspace/GDM_evidence_boundary_repo/results/R25_allelic_motif.json'
CS = json.load(open('/tmp/r24/cs_snps38.json'))
PFM_DIR = '/tmp/jaspar_pfm'
FLANK = 20

# --- 加载 JASPAR PFMs ---
motifs = {}
for f in glob.glob(os.path.join(PFM_DIR, '*.jaspar')):
    lines = open(f).read().strip().split('\n')
    mid = lines[0].strip()
    # >MA0140.3    FOXA2
    parts = mid.split()
    mid_id = parts[0][1:]; name = parts[1] if len(parts) > 1 else mid_id
    counts = []
    cur = []
    for ln in lines[1:]:
        ln = ln.strip()
        if ln.startswith('>'):
            break
        if ln:
            cur.append([float(x) for x in ln.replace("[","").replace("]","").split()[1:]])
    if len(cur) == 4 and len({len(r) for r in cur}) == 1:
        counts = cur
        motifs[mid_id] = (name, counts)
print('motifs loaded:', len(motifs))

LOG2 = math.log(2)
def pwm(counts):
    n = [sum(c[i] for c in counts) for i in range(len(counts[0]))]
    L = len(n)
    pc = math.sqrt(max(n))
    pwm = []
    for j in range(L):
        row = [(counts[b][j] + pc) / (n[j] + 4 * pc) for b in range(4)]
        pwm.append([LOG2 * math.log(p / 0.25) for p in row])
    return pwm, L

def best_score(pwm, L, seq):
    comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
    rc = ''.join(comp.get(c, 'N') for c in reversed(seq))
    best = -1e9
    for s in (seq, rc):
        for st in range(len(s) - L + 1):
            w = s[st:st + L]
            if 'N' in w: continue
            sc = 0.0
            ok = True
            for i, c in enumerate(w):
                b = 'ACGT'.find(c)
                if b < 0: ok = False; break
                sc += pwm[i][b]
            if ok and sc > best: best = sc
    return best

PWMS = {}
for mid, (name, counts) in motifs.items():
    p, L = pwm(counts)
    PWMS[mid] = (name, p, L)

# --- 取参考序列 (Ensembl REST, GRCh38) ---
def fetch_seq(chr_, start, end):
    url = f'https://rest.ensembl.org/sequence/region/human/{chr_}:{start}..{end}'
    req = urllib.request.Request(url, headers={'Content-Type': 'application/json'})
    for att in range(6):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.load(r)['seq']
        except Exception as e:
            print('seq retry', chr_, start, repr(e)[:50]); time.sleep(6)
    return None

ISLET_TFS = {'FOXA2','NEUROD1','PDX1','NKX2-2','MAFA','MAFB','HNF1A','HNF4A','ISL1',
             'PAX6','NKX6-1','LMX1A','HLXB9','ONECUT1','ONECUT2','NEUROG3','SOX6','RFX6','GLIS3','PTF1A'}

results = {}
for rs, info in CS.items():
    pos = info['pos38']; ref = info['vids'][0].split('_')[2]
    alts = [v.split('_')[3] for v in info['vids'] if v.split('_')[3] != ref]
    s = fetch_seq(info['vids'][0].split('_')[0], pos - FLANK, pos + FLANK)
    if s is None:
        results[rs] = {'error': 'seq fetch failed'}; continue
    if s[FLANK] != ref.upper():
        results[rs] = {'error': f'REF mismatch {s[FLANK]} vs {ref}'}
        print(rs, 'REF mismatch', s[FLANK], ref); continue
    refm = s.upper()[:FLANK] + ref.upper() + s.upper()[FLANK + 1:]
    entry = {'pos38': pos, 'ref': ref, 'alts': alts, 'disruptions': []}
    for alt in alts:
        altm = s.upper()[:FLANK] + alt.upper() + s.upper()[FLANK + 1:]
        for mid, (name, p, L) in PWMS.items():
            sr = best_score(p, L, refm); sa = best_score(p, L, altm)
            d = sa - sr
            if d < -1.5 or (name in ISLET_TFS and abs(d) > 0.3):
                entry['disruptions'].append({
                    'motif': mid, 'tf': name, 'alt': alt,
                    'ref_score': round(sr, 2), 'alt_score': round(sa, 2), 'delta': round(d, 2),
                    'islet_tf': name in ISLET_TFS})
    entry['disruptions'].sort(key=lambda x: x['delta'])
    results[rs] = entry
    print(rs, 'hits:', len(entry['disruptions']), flush=True)

json.dump(results, open(OUT, 'w'), indent=1)
print('saved', OUT)
