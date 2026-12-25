#!/usr/bin/env python3
"""R21: Cross Gu2025 GDM leads with EGG placental-weight GWAS (Beaumont 2023).
Files: maternal-genotype (n=61,228) and fetal-genotype (n=65,405) effects,
GRCh37, ~11M variants each. Stream scan for (a) exact lead rsID hits,
(b) +/-500kb locus-window minimum-P SNP per lead (EUR LD proxy, sensitivity only).
Descriptive orthogonality check -> maternal placental mechanism dimension (R1/R4).
NOT independent GDM replication.
"""
import gzip, json, os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'R21_placental_weight.json')
FILES = {
    "maternal": ("/tmp/r21/pw_maternal_sex_gest.gz", "maternal effect (n=61,228)"),
    "fetal": ("/tmp/r21/pw_fetal_sex_gest.gz", "fetal effect (n=65,405)"),
}
LEADS = [
    ("rs10758593", "GLIS3", 4292083, "9"), ("rs2233580", "PAX4", 127253550, "11"),
    ("rs35859536", "SLC30A8", 118191475, "8"), ("rs4148646", "KCNJ11", 17415190, "11"),
    ("rs10466351", "MTNR1B", 92697981, "11"), ("rs10487796", "DGKB", 15063430, "7"),
    ("rs9348441", "CDKAL1", 20680678, "6"), ("rs2882298", "PCSK1", 95727175, "5"),
    ("rs6113722", "FOXA2", 22557099, "20"), ("rs10795945", "NUDT5", 12302607, "10"),
    ("rs149336329", "MYO5C", 52587740, "15"),
]
lead_rs = {l[0]: l for l in LEADS}
W = 500000
from collections import defaultdict
lead_by_chr = defaultdict(list)
for rs, gene, pos, ch in LEADS:
    lead_by_chr[ch].append((rs, gene, pos))

results = {rs: {"gene": gene, "pos37": pos} for rs, gene, pos, _ in LEADS}

def scan(path, tag):
    # first pass: detect header/columns
    hits = {}   # rsid -> row
    best = {}   # (rs, locus window) -> best row
    n = 0
    with gzip.open(path, 'rt') as f:
        header = f.readline().rstrip('\n')
        cols = header.split('\t')
        idx = {c.strip().lower(): i for i, c in enumerate(cols)}
        # find columns
        i_rs = idx.get('markername', idx.get('rsid', idx.get('rs', idx.get('snp'))))
        i_chr = idx.get('chromosome', idx.get('chr'))
        i_pos = idx.get('base_pair_location', idx.get('pos', idx.get('bp', idx.get('position'))))
        i_ea = idx.get('allele1')
        i_oa = idx.get('allele2')
        i_eaf = idx.get('freq1')
        i_beta = idx.get('effect')
        i_se = idx.get('stderr')
        i_p = idx.get('p-value', idx.get('p', idx.get('pvalue')))
        i_n = idx.get('totalsamplesize')
        print(tag, "idx:", dict(rs=i_rs, chr=i_chr, pos=i_pos, ea=i_ea, beta=i_beta, p=i_p), flush=True)
        print(tag, "idx:", dict(rs=i_rs, chr=i_chr, pos=i_pos, ea=i_ea, beta=i_beta, se=i_se, p=i_p, n=i_n), flush=True)
        if None in (i_rs, i_pos, i_p):
            raise RuntimeError(f"{tag}: cannot identify columns from header: {cols}")
        amb = 0
        for line in f:
            n += 1
            p = line.split('\t')
            rs = p[i_rs]
            hit = lead_rs.get(rs)
            if hit:
                try:
                    row = dict(rsid=rs, gene=hit[1], pos=int(p[i_pos]) if p[i_pos] not in ('NA','') else None,
                               ea=p[i_ea] if i_ea is not None else None,
                               oa=p[i_oa] if i_oa is not None else None,
                               eaf=p[i_eaf] if i_eaf is not None else None,
                               beta=float(p[i_beta]) if i_beta is not None else None,
                               se=float(p[i_se]) if i_se is not None else None,
                               p=float(p[i_p]), n=p[i_n] if i_n is not None else None)
                except Exception as e:
                    row = dict(rsid=rs, gene=hit[1], parse_error=str(e))
                hits[rs] = row
                if row.get('ea') and row.get('oa'):
                    pair = {row['ea'].upper(), row['oa'].upper()}
                    if pair == {'A', 'T'} or pair == {'C', 'G'}:
                        amb += 1
                        row['ambiguous'] = True
                # register locus window key
                key = (hit[1], hit[2])
            # locus-window best: check against all leads on same chromosome (cheap: ~1 lead/chr mostly)
            if hit:
                pass
        return header, cols, n, hits

# Two-pass approach per file: pass1 exact rsID; pass2 window-min for leads present
# Simpler: single pass, collect rows within windows of leads (needs chr known per line).
# Leads are on 9 distinct chromosomes; window filtering per line via chr->pos set.
def scan_full(path, tag):
    info = {}
    with gzip.open(path, 'rt') as f:
        header = f.readline().rstrip('\n')
        cols = header.split('\t')
        idx = {c.strip().lower(): i for i, c in enumerate(cols)}
        i_rs = idx.get('markername', idx.get('rsid', idx.get('rs', idx.get('snp'))))
        i_chr = idx.get('chromosome', idx.get('chr'))
        i_pos = idx.get('base_pair_location', idx.get('pos', idx.get('bp', idx.get('position'))))
        i_ea = idx.get('allele1')
        i_oa = idx.get('allele2')
        i_eaf = idx.get('freq1')
        i_beta = idx.get('effect')
        i_se = idx.get('stderr')
        i_p = idx.get('p-value', idx.get('p', idx.get('pvalue')))
        i_n = idx.get('totalsamplesize')
        print(tag, "idx:", dict(rs=i_rs, chr=i_chr, pos=i_pos, ea=i_ea, beta=i_beta, p=i_p), flush=True)
        # build chr -> [(rs, gene, leadpos)]
        from collections import defaultdict
        cb = defaultdict(list)
        for rs, gene, pos, _ in LEADS:
            cb[None].append((rs, gene, pos))  # chr unknown until line read; match by pos later
        n = 0
        lead_hits = {}
        win_best = {}  # rs -> dict row
        for line in f:
            n += 1
            p = line.rstrip('\n').split('\t')
            rs = p[i_rs]
            if rs in lead_rs:
                row = dict(rsid=rs, gene=lead_rs[rs][1],
                           ea=p[i_ea] if i_ea is not None else None,
                           oa=p[i_oa] if i_oa is not None else None,
                           eaf=p[i_eaf] if i_eaf is not None else None,
                           beta=float(p[i_beta]) if i_beta is not None else None,
                           se=float(p[i_se]) if i_se is not None else None,
                           p=float(p[i_p]), ncol=p[i_n] if i_n is not None else None)
                if row.get('ea') and row.get('oa'):
                    pair = {row['ea'].upper(), row['oa'].upper()}
                    if pair in ({'A','T'},{'C','G'}):
                        row['ambiguous'] = True
                lead_hits[rs] = row
                continue
            # window: cheap positional check without chr parse (pos alone could collide across chr)
            # -> parse chr int quickly
            try:
                pos = int(p[i_pos])
            except Exception:
                continue
            chv = p[i_chr].strip().lower().replace('chr','')
            for rs2, gene, lpos in lead_by_chr.get(chv, []):
                if abs(pos - lpos) <= W:
                    try:
                        chrv = p[i_chr]
                    except Exception:
                        chrv = '?'
                    # verify chromosome matches lead chr from dingo (use pos+window only;
                    # collisions across chr are resolved by matching lead chr later)
                    try:
                        pp = float(p[i_p])
                    except Exception:
                        continue
                    if rs2 not in win_best or pp < win_best[rs2]['p']:
                        win_best[rs2] = dict(rsid=rs, pos=pos, chrom=chv, p=pp,
                                             ea=p[i_ea] if i_ea is not None else None,
                                             beta=float(p[i_beta]) if i_beta is not None else None,
                                             se=float(p[i_se]) if i_se is not None else None)
            if n % 2000000 == 0:
                print(tag, n, flush=True)
        return header, n, lead_hits, win_best

for tag, (path, desc) in FILES.items():
    header, n, lead_hits, win_best = scan_full(path, tag)
    print(tag, "scanned", n, "rows; lead hits:", list(lead_hits), flush=True)
    for rs, rec in results.items():
        rec[tag] = {
            "source": desc,
            "n_file_rows": n,
            "lead_row": lead_hits.get(rs),
            "window_best_500kb": win_best.get(rs),
        }

# Gu2025 lead effect allele from dingo raw (for alignment)
try:
    dingo = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'dingo_leads_raw.json')))['GDM']
    for rs, rec in results.items():
        if rs in dingo:
            rec['gu_ea'] = dingo[rs]['EA']; rec['gu_nea'] = dingo[rs]['NEA']
            rec['gu_beta'] = float(dingo[rs]['BETA_M_ADJ']); rec['gu_p_mat'] = float(dingo[rs]['P_M_META'])
            for tag in ('maternal', 'fetal'):
                lr = rec[tag]['lead_row']
                if lr and lr.get('ea') and lr.get('oa'):
                    ea, oa = lr['ea'].upper(), lr['oa'].upper()
                    gea, gonea = rec['gu_ea'].upper(), rec['gu_nea'].upper()
                    if ea == gea:
                        lr['sign'] = 1
                    elif ea == gonea:
                        lr['sign'] = -1
                    else:
                        lr['sign'] = None
except Exception as e:
    results['_dingo_error'] = str(e)

out = {
  "method": "Full stream scan of EGG placental-weight GWAS (Beaumont 2023, Nat Genet, GRCh37) for 11 Gu2025 lead rsIDs and +/-500kb window minimum-P SNP. Sign alignment via effect-allele match to Gu2025 discovery EA. Locus-window result is an EUR-LD proxy (sensitivity only); SNP-level exact rsID match is primary. Descriptive orthogonality of GDM leads against maternal/fetal placental-weight genetic architecture; NOT independent GDM replication.",
  "sources": {"maternal": "https://egg-consortium.org/PW/pw_maternal_sex_gest.gz (n=61,228)", 
              "fetal": "https://egg-consortium.org/PW/pw_fetal_sex_gest.gz (n=65,405)",
              "ref": "Beaumont RN et al., Nat Genet 2023, PMID 37798380"},
  "leads": results,
}
with open(OUT, 'w') as f:
    json.dump(out, f, ensure_ascii=False, indent=1)
print("saved", OUT, flush=True)
