#!/usr/bin/env python3
"""R21b: EUR r2 between PCSK1 lead rs2882298 (GRCh37 5:95727175) and placental-weight
window SNP rs3822683 (5:96080883), via 1000G phase3 tabix linear-index targeted
byte-range query (method validated in R15_fg_sparse.py)."""
import gzip, json, os, struct, subprocess, time, urllib.request

VCF = "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr5.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
TBI = VCF + ".tbi"
PANEL = "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
TARGET = {"rs2882298", "rs3822683", "rs192359313", "rs538707340"}
CHR, WIN_BEG, WIN_END = "5", 95700000, 96220000
D = "/tmp/r21"

def get(url, rng=None):
    req = urllib.request.Request(url)
    if rng:
        req.add_header("Range", f"bytes={rng[0]}-{rng[1]}")
    for k in range(5):
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.read()
        except Exception as e:
            print("retry", k, e)
            time.sleep(min(10, 1.5*(k+1)))
    raise RuntimeError("download failed")

def parse_tbi_full(b):
    magic, n_ref, fmt, seq_col, beg_col, end_col, meta, skip, l_nm = struct.unpack_from('<4siiiiiiii', b, 0)
    names = b[36:36+l_nm].rstrip(b'\0').decode().split('\0')
    off = 36 + l_nm
    imap = {}
    for i in range(min(n_ref, len(names))):
        n_bin, = struct.unpack_from('<i', b, off); off += 4
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from('<II', b, off); off += 8
            off += 16 * n_chunk
        n_intv, = struct.unpack_from('<i', b, off); off += 4
        ioff = struct.unpack_from('<' + str(n_intv) + 'Q', b, off); off += 8 * n_intv
        imap[names[i].replace('chr','')] = ioff
    return imap

def main():
    tbip = os.path.join(D, "1kg_chr5.tbi")
    if not os.path.exists(tbip):
        open(tbip, 'wb').write(get(TBI))
    imap = parse_tbi_full(gzip.open(tbip, 'rb').read())
    arr = imap[CHR]
    a = max(0, WIN_BEG // 16384); b = min(len(arr)-1, WIN_END // 16384)
    v0 = arr[a]; v1 = arr[b+1] if b+1 < len(arr) else 0
    p0 = v0 >> 16
    p1 = (v1 >> 16) if v1 > 0 else None
    if p1 is None:
        p1 = p0 + 50_000_000
    print(f"byte range {p0}-{p1+65535} ({(p1-p0)/1e6:.1f} MB)")
    buf = get(VCF, (p0, p1 + 65535))
    proc = subprocess.run(['gzip','-dc'], input=buf, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    lines = proc.stdout.decode('utf-8','replace').split('\n')
    header = next((l for l in lines if l.startswith('#CHROM')), None)
    samples = header.split('\t')[9:] if header else []
    print("samples:", len(samples))
    recs = {}
    for l in lines:
        if not l or l.startswith('#'):
            continue
        p = l.split('\t')
        if len(p) < 11:
            continue
        if p[2] in TARGET:
            recs[p[2]] = dict(pos=int(p[1]), ref=p[3], alt=p[4], cols=p[9:])
    print("targets found:", list(recs))
    panel = get(PANEL).decode()
    pop = {}
    for ln in panel.strip().split('\n')[1:]:
        f = ln.split('\t')
        pop[f[0]] = f[2]
    recs2 = {}
    for rs, v in recs.items():
        smp = v['cols']
        if len(smp) != len(samples):
            m = dict(zip(samples, smp)); smp = [m[s] for s in samples]
        gt = []
        ok = True
        for i, s in enumerate(samples):
            if pop.get(s) != 'EUR':
                continue
            g = smp[i].split(':')[0].replace('|','/').split('/')
            if any(x == '.' for x in g):
                ok = False; break
            try:
                gt.append(sum(int(x) for x in g))
            except ValueError:
                ok = False; break
        recs2[rs] = dict(pos=v['pos'], ref=v['ref'], alt=v['alt'], gt=gt if ok else None)
        print(rs, v['pos'], v['ref'], v['alt'], 'EUR_gt_n=%s' % (len(gt) if ok else 'FAIL'))
    def r2(x, y):
        mx, my = sum(x)/len(x), sum(y)/len(y)
        cov = sum((aa-mx)*(bb-my) for aa, bb in zip(x, y))
        vx = sum((aa-mx)**2 for aa in x); vy = sum((bb-my)**2 for bb in y)
        return cov*cov/(vx*vy) if vx > 0 and vy > 0 else 0.0
    lds = {}
    ks = [k for k, v in recs2.items() if v['gt']]
    for i, a1 in enumerate(ks):
        for b1 in ks[i+1:]:
            lds[f"{a1}|{b1}"] = round(r2(recs2[a1]['gt'], recs2[b1]['gt']), 4)
    print("EUR r2:", lds)
    out = dict(chrom=CHR, window=[WIN_BEG, WIN_END],
               source="1000G phase3 v5b GRCh37 EUR",
               snps={k: {kk: vv for kk, vv in v.items() if kk != 'gt'} for k, v in recs2.items()},
               r2=lds)
    outp = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'R21b_ld1000g.json')
    json.dump(out, open(outp, 'w'), indent=1)
    print("saved", outp)

if __name__ == '__main__':
    main()
