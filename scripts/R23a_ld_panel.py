#!/usr/bin/env python3
"""R23a: Extract 1000G phase3 (GRCh37 v5b) genotype dosages for CDKAL1 (chr6) and
GLIS3 (chr9) lead +/-500kb regions, for EUR and EAS (CHB+CHS) reference panels,
via tabix linear-index targeted byte-range queries (method validated in R21b).
Output: /tmp/r23/{ld_chrom6_eas.tsv,ld_chrom6_eur.tsv,ld_chrom9_eas.tsv,ld_chrom9_eur.tsv}
Columns: rsid pos ref alt (dosages on ALT allele)
"""
import gzip, os, struct, subprocess, time, urllib.request

BASE = "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
PANEL = BASE + "integrated_call_samples_v3.20130502.ALL.panel"
D = "/tmp/r23"
os.makedirs(D, exist_ok=True)

REGIONS = [
    # (chrom, beg, end)  GRCh37
    ("6", 20680678 - 500000, 20680678 + 500000, "6"),
    ("9", 4292083 - 500000, 4292083 + 500000, "9"),
]

def get(url, rng=None, tries=6):
    req = urllib.request.Request(url)
    if rng:
        req.add_header("Range", f"bytes={rng[0]}-{rng[1]}")
    for k in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                return r.read()
        except Exception as e:
            print("  retry", k, e, flush=True)
            time.sleep(min(20, 2 * (k + 1)))
    raise RuntimeError("download failed: " + url)

def parse_tbi_full(b):
    magic, n_ref, fmt, seq_col, beg_col, end_col, meta, skip, l_nm = struct.unpack_from('<4siiiiiiii', b, 0)
    names = b[36:36 + l_nm].rstrip(b'\0').decode().split('\0')
    off = 36 + l_nm
    imap = {}
    for i in range(min(n_ref, len(names))):
        n_bin, = struct.unpack_from('<i', b, off); off += 4
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from('<II', b, off); off += 8
            off += 16 * n_chunk
        n_intv, = struct.unpack_from('<i', b, off); off += 4
        ioff = struct.unpack_from('<' + str(n_intv) + 'Q', b, off); off += 8 * n_intv
        imap[names[i].replace('chr', '')] = ioff
    return imap

def fetch_region(chrom, beg, end):
    vcf = BASE + f"ALL.chr{chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    tbip = os.path.join(D, f"chr{chrom}.tbi")
    if not os.path.exists(tbip):
        open(tbip, 'wb').write(get(vcf + ".tbi"))
    imap = parse_tbi_full(gzip.open(tbip, 'rb').read())
    arr = imap[chrom]
    a = max(0, beg // 16384); b = min(len(arr) - 1, end // 16384 + 2)
    v0 = arr[a]; v1 = arr[b + 1] if b + 1 < len(arr) else 0
    p0 = v0 >> 16
    p1 = (v1 >> 16) if v1 > 0 else p0 + 60_000_000
    print(f"chr{chrom} {beg}-{end}: byte range {p0}-{p1+65535} ({(p1-p0)/1e6:.1f} MB)", flush=True)
    buf = get(vcf, (p0, p1 + 65535))
    proc = subprocess.run(['gzip', '-dc'], input=buf, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    lines = proc.stdout.decode('utf-8', 'replace').split('\n')
    header = next((l for l in lines if l.startswith('#CHROM')), None)
    if header is None:
        # ranged slice excludes file header; fetch it separately
        hbuf = get(vcf, (0, 2_000_000))
        hproc = subprocess.run(['gzip', '-dc'], input=hbuf, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        header = next(l for l in hproc.stdout.decode('utf-8', 'replace').split('\n') if l.startswith('#CHROM'))
        print(f"chr{chrom}: header fetched separately", flush=True)
    return header, lines

def main():
    panel = get(PANEL).decode()
    pop = {}
    for ln in panel.strip().split('\n')[1:]:
        f = ln.split('\t')
        pop[f[0]] = (f[1] if len(f) > 1 else '', f[2] if len(f) > 2 else '')  # (pop, super_pop)
    pops = {"eur": {k for k, v in pop.items() if v[1] == 'EUR'},
            "eas": {k for k, v in pop.items() if v[0] in ('CHB', 'CHS')}}
    for chrom, beg, end, tag in REGIONS:
        header, lines = fetch_region(chrom, beg, end)
        samples = header.split('\t')[9:]
        idx = {pp: [i for i, s in enumerate(samples) if s in pops[pp]] for pp in pops}
        print(f"chr{chrom}: samples EUR={len(idx['eur'])} EAS={len(idx['eas'])}", flush=True)
        out = {pp: [] for pp in pops}
        nvar = 0
        for l in lines:
            if not l or l.startswith('#'):
                continue
            p = l.split('\t')
            if len(p) < 11:
                continue
            try:
                pos = int(p[1])
            except ValueError:
                continue
            if not (beg <= pos <= end):
                continue
            nvar += 1
            ref, alt = p[3], p[4]
            if len(ref) > 1 or len(alt) > 1 or ',' in alt or alt == '.':
                continue
            cols = p[9:]
            if len(cols) != len(samples):
                continue  # truncated tail line
            rs = p[2] if p[2] != '.' else f"pos{chrom}_{pos}"
            for pp in pops:
                gt = []
                ok = True
                for i in idx[pp]:
                    g = cols[i].split(':')[0].replace('|', '/').split('/')
                    if any(x == '.' for x in g):
                        ok = False; break
                    try:
                        gt.append(sum(int(x) for x in g))
                    except ValueError:
                        ok = False; break
                if ok and gt:
                    out[pp].append((rs, pos, ref, alt, gt))
        for pp in pops:
            fp = os.path.join(D, f"ld_chr{chrom}_{pp}.tsv")
            with open(fp, 'w') as f:
                for rs, pos, ref, alt, gt in out[pp]:
                    f.write(f"{rs}\t{pos}\t{ref}\t{alt}\t" + ','.join(map(str, gt)) + "\n")
            print(f"chr{chrom} {pp}: wrote {len(out[pp])} SNPs -> {fp}", flush=True)

if __name__ == '__main__':
    main()
