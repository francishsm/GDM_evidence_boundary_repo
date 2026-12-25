#!/usr/bin/env python3
"""R22: Extract Gu2025 GDM (GCST90566419) and EGG placental-weight (maternal/fetal)
summary stats for 11 lead regions +/-500kb; align alleles, intersect rsIDs,
emit per-lead TSVs for coloc.abf in R."""
import gzip, json, os
from pyliftover import LiftOver

LEADS = [
    ("rs10758593", "GLIS3", 4292083, "9"), ("rs2233580", "PAX4", 127253550, "11"),
    ("rs35859536", "SLC30A8", 118191475, "8"), ("rs4148646", "KCNJ11", 17415190, "11"),
    ("rs10466351", "MTNR1B", 92697981, "11"), ("rs10487796", "DGKB", 15063430, "7"),
    ("rs9348441", "CDKAL1", 20680678, "6"), ("rs2882298", "PCSK1", 95727175, "5"),
    ("rs6113722", "FOXA2", 22557099, "20"), ("rs10795945", "NUDT5", 12302607, "10"),
    ("rs149336329", "MYO5C", 52587740, "15"),
]
W = 500000
OUT = "/tmp/r22"
os.makedirs(OUT, exist_ok=True)
GU = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion/GCST90566419_full.tsv.gz"
PW = {"maternal": "/tmp/r21/pw_maternal_sex_gest.gz", "fetal": "/tmp/r21/pw_fetal_sex_gest.gz"}

def region_of(chr_, pos):
    for rs, gene, lpos, lch in LEADS:
        if chr_ == lch and abs(pos - lpos) <= W:
            return rs
    return None

def stream_gu():
    rows = {}
    lo = LiftOver('/tmp/hg38ToHg19.over.chain.gz')
    with gzip.open(GU, 'rt') as f:
        f.readline()
        for line in f:
            p = line.rstrip('\n').split('\t')
            try:
                ch38, pos38 = p[0], int(p[1])
            except Exception:
                continue
            res = lo.convert_coordinate('chr' + ch38 if not ch38.startswith('chr') else ch38, pos38)
            if not res or res[0][0].replace('chr','') != ch38:
                continue
            ch, pos = ch38, res[0][1]
            reg = region_of(ch, pos)
            if reg:
                try:
                    rows.setdefault(reg, []).append(dict(rs=p[8], pos=pos, ea=p[2], oa=p[3],
                        beta=float(p[4]), se=float(p[5]), eaf=float(p[6]), p=float(p[7]), n=int(p[9]), pos37=pos))
                except Exception:
                    continue
    return rows

def stream_pw(path, tag):
    rows = {}
    with gzip.open(path, 'rt') as f:
        f.readline()
        for line in f:
            p = line.rstrip('\n').split('\t')
            try:
                ch, pos = p[16].strip().replace('chr',''), int(p[17])
            except Exception:
                continue
            reg = region_of(ch, pos)
            if reg:
                try:
                    rows.setdefault(reg, []).append(dict(rs=p[0], pos=pos, ea=p[1], oa=p[2],
                        eaf=float(p[3]), beta=float(p[7]), se=float(p[8]), p=float(p[9]),
                        n=int(p[15]) if p[15] not in ('', 'NA') else 0))
                except Exception:
                    continue
    return rows

print("streaming Gu2025...", flush=True)
gu = stream_gu()
print({k: len(v) for k, v in gu.items()}, flush=True)
pw = {}
for tag, path in PW.items():
    print("streaming", tag, flush=True)
    pw[tag] = stream_pw(path, tag)
    print({k: len(v) for k, v in pw[tag].items()}, flush=True)

# intersect per region, align EGG to Gu EA
meta = []
for rs, gene, lpos, lch in LEADS:
    g = {r['pos']: r for r in gu.get(rs, [])}
    for tag in ('maternal', 'fetal'):
        e = {r['pos']: r for r in pw[tag].get(rs, [])}
        common = set(g) & set(e)
        out = f"{OUT}/{rs}_{tag}.tsv"
        n_written = 0
        with open(out, 'w') as f:
            f.write("rsid\tgu_beta\tgu_se\tgu_eaf\tgu_p\tgu_n\tgu_s\tma_beta\tma_se\tma_eaf\tma_p\tma_n\taligned\n")
            for r_ in sorted(common):
                gg, ee = g[r_], e[r_]
                if gg['eaf'] <= 0.01 or gg['eaf'] >= 0.99: continue
                if ee['eaf'] <= 0.01 or ee['eaf'] >= 0.99: continue
                if ee['n'] < 1000: continue
                gea, goa, eea, eoa = gg['ea'].upper(), gg['oa'].upper(), ee['ea'].upper(), ee['oa'].upper()
                if gea == eea and goa == eoa:
                    al = 1
                elif gea == eoa and goa == eea:
                    al = -1
                else:
                    continue  # allele mismatch -> drop
                ma_beta = ee['beta'] * al
                f.write(f"{gg['rs']}\t{gg['beta']}\t{gg['se']}\t{gg['eaf']}\t{gg['p']}\t{gg['n']}\t{12024/79869:.6f}\t"
                        f"{ma_beta}\t{ee['se']}\t{ee['eaf']}\t{ee['p']}\t{ee['n']}\t{al}\n")
                n_written += 1
        meta.append(dict(lead=rs, gene=gene, tag=tag, n_common=n_written, file=out))
        print(rs, gene, tag, "n_common:", n_written, flush=True)

json.dump(meta, open(f"{OUT}/meta.json", 'w'), indent=1)
print("done", flush=True)
