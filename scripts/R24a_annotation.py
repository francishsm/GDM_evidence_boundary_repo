"""R24a: CS 变异功能注释交叉（GTEx eQTL + Roadmap 胰岛/胰腺染色质 + Ensembl 调控特征）."""
import json, gzip, urllib.request, time, os

OUT = '/workspace/GDM_evidence_boundary_repo/results/R24_cs_functional_annotation.json'
CS = json.load(open('/tmp/r24/cs_snps.json'))

def get(url, tries=3, timeout=90):
    for i in range(tries):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'}), timeout=timeout).read()
        except Exception as e:
            print('  retry', i, e, flush=True)
            time.sleep(4)
    return None

# ---------- 1. GTEx v8 variant-level eQTL ----------
def gtex_eqtl(vid):
    js = get(f"https://gtexportal.org/api/v2/association/singleTissueEqtl?variantId={vid}&itemsPerPage=250")
    if not js:
        return None
    try:
        return json.loads(js).get('data', [])
    except Exception:
        return None

gtex = {}
for rs, rec in CS.items():
    hits = []
    for vid in rec['vids']:
        d = gtex_eqtl(vid)
        if d:
            hits += [{k: h.get(k) for k in ('variantId', 'gencodeId', 'geneSymbol', 'tissueSiteDetailId', 'pValue', 'nes')}
                     for h in d]
        time.sleep(1)
    gtex[rs] = hits
    print(rs, 'gtex tissues:', len(hits), [h['tissueSiteDetailId'] for h in hits][:6], flush=True)

# ---------- 2. Roadmap E061 (pancreatic islet) / E062 (pancreas) chromatin states ----------
def load_states(path):
    states = {}
    with gzip.open(path, 'rt') as f:
        for line in f:
            p = line.split('\t')
            if len(p) < 4:
                continue
            if p[0] not in ('chr6', 'chr9'):
                continue
            states.setdefault(p[0], []).append((int(p[1]), int(p[2]), p[3].strip()))
    return states

def state_at(states, chrom, pos):
    arr = states.get('chr' + chrom, [])
    for b, e, st in arr:
        if b <= pos < e:
            return st
    return None

states = {'E087_islet': load_states('/tmp/r24/E087.bed.gz'), 'E098_pancreas': load_states('/tmp/r24/E098.bed.gz')}
chrom_states = {}
for rs, rec in CS.items():
    chrom = '6' if rec['gene'] == 'CDKAL1' else '9'
    p = rec['pos37']
    chrom_states[rs] = {tag: state_at(s, chrom, p) for tag, s in states.items()}
    print(rs, chrom_states[rs], flush=True)

# ---------- 3. Ensembl regulatory features (GRCh37 overlap) ----------
def ensembl_reg(chrom, pos):
    js = get(f"https://grch37.rest.ensembl.org/overlap/region/Homo_sapiens/{chrom}:{pos}-{pos}?feature=regulatory;content-type=application/json")
    if not js:
        return []
    try:
        d = json.loads(js)
        return [{k: r.get(k) for k in ('source', 'feature_type', 'description')} for r in d]
    except Exception:
        return []

reg = {}
for rs, rec in CS.items():
    chrom = '6' if rec['gene'] == 'CDKAL1' else '9'
    reg[rs] = ensembl_reg(chrom, rec['pos37'])
    print(rs, 'reg features:', len(reg[rs]), flush=True)
    time.sleep(1)

res = {
    'source_note': 'GTEx v8 singleTissueEqtl variant-level REST (GRCh38 variant IDs, multi-allelic per-biallelic-combo probes); '
                   'Roadmap Epigenomics 15-coreMarks mnemonics (GRCh37): E087 pancreatic islet (ENCSR034KRZ, alias roadmap-epigenomics:E087), E098 pancreas whole tissue (ENCSR005DUS); '
                   'Ensembl GRCh37 REST regulatory feature overlap. Descriptive annotation of Gu2025 SuSiE 95% credible-set variants (R23); '
                   'hypothesis-generating, not causal inference.',
    'cs_snps': CS, 'gtex_eqtl': gtex, 'chromatin_states': chrom_states, 'regulatory_features': reg,
}
json.dump(res, open(OUT, 'w'), ensure_ascii=False, indent=1)
print('saved', OUT)
