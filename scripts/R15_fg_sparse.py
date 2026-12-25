import gzip, struct, json, urllib.request, os, math, time
D = os.path.dirname(os.path.abspath(__file__))
BASE = "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/"
LEADS = json.load(open('/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r13/R13_lead_hg38.json'))
# GRCh38 target positions (10 leads); PAX4 has no GRCh38 coordinate in EAS/EUR source -> rsID-only attempt
TARGET = {}
for r in LEADS:
    hg = r['hg38'].get('EAS') or r['hg38'].get('EUR')
    if hg:
        TARGET[r['rsid']] = dict(gene=r['gene'], chr=str(hg['chrom']).replace('chr',''), pos=int(hg['pos']))
RS2GENE = {r['rsid']: r['gene'] for r in LEADS}
WIN = 3000

def get(url, retries=14):
    for k in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return r.read()
        except Exception as e:
            if k == retries - 1: raise
            time.sleep(min(8, 1.5 * (k + 1)))

def parse_tbi(b):
    magic, n_ref, fmt, seq_col, beg_col, end_col, meta, skip, l_nm = struct.unpack_from('<4siiiiiiii', b, 0)
    names = b[36:36+l_nm].rstrip(b'\0').decode().split('\0')
    off = 36 + l_nm
    imap = {}
    for i in range(min(n_ref, len(names))):
        n_bin, = struct.unpack_from('<i', b, off); off += 4
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from('<II', b, off); off += 8
            for _ in range(n_chunk):
                cb, ce = struct.unpack_from('<QQ', b, off); off += 16
        n_intv, = struct.unpack_from('<i', b, off); off += 4
        ioff = struct.unpack_from('<' + str(n_intv) + 'Q', b, off); off += 8 * n_intv
        imap[names[i].replace('chr','')] = ioff
    return imap

def bgzf_blocks(buf):
    """Yield decompressed lines from concatenated BGZF blocks in buf."""
    i = 0
    n = len(buf)
    while i + 18 <= n:
        if buf[i] == 0x1f and buf[i+1] == 0x8b and buf[i+2] == 0x8 and buf[i+3] == 0x4:
            xlen, = struct.unpack_from('<H', buf, i+10)
            p = i + 12
            bsize = None
            while p + 4 <= i + 12 + xlen:
                si1, si2, slen = struct.unpack_from('<BBH', buf, p)
                if si1 == 66 and si2 == 67:
                    bsize, = struct.unpack_from('<H', buf, p+4)
                    break
                p += 4 + slen
            if bsize is None or i + bsize + 1 > n:
                i += 1; continue
            try:
                out = zlib.decompress(buf[i:i+bsize+1], 31)
                yield out.decode('utf-8', 'replace')
            except Exception:
                pass
            i += bsize + 1
        else:
            i += 1

import zlib

def fetch_endpoint(ep):
    tbip = f"{D}/fg_{ep}.gz.tbi"
    if not os.path.exists(tbip):
        open(tbip, 'wb').write(get(BASE + f"finngen_R13_{ep}.gz.tbi"))
    imap = parse_tbi(gzip.open(tbip, 'rb').read())
    spans = []
    for rs, t in TARGET.items():
        ch, pos = t['chr'], t['pos']
        arr = imap.get(ch)
        if arr is None:
            print('  no ref', ch, ep); continue
        a = max(0, (pos - WIN) // 16384)
        b = min(len(arr)-1, (pos + WIN) // 16384)
        v0 = arr[a]; v1 = arr[b+1] if b+1 < len(arr) else 0
        p0 = v0 >> 16; p1 = (v1 >> 16) if v1 > 0 else None
        spans.append((p0, p1, rs))
    # merge spans
    spans.sort()
    merged = []
    for p0, p1, rs in spans:
        if merged and p0 <= merged[-1][1] + 65536:
            merged[-1][1] = max(merged[-1][1], p1 if p1 else p0 + 131072)
        else:
            merged.append([p0, p1 if p1 else p0 + 131072])
    hits = {rs: None for rs in TARGET}
    total_bytes = 0
    for p0, p1 in merged:
        if p1 is None: continue
        buf = get(BASE + f"finngen_R13_{ep}.gz", p0, p1 + 65535) if False else None
        req = urllib.request.Request(BASE + f"finngen_R13_{ep}.gz", headers={'Range': f'bytes={p0}-{p1+65535}'})
        with urllib.request.urlopen(req, timeout=120) as r:
            buf = r.read()
        total_bytes += len(buf)
        import subprocess
        proc = subprocess.run(['gzip','-dc'], input=buf, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        for line in proc.stdout.decode('utf-8','replace').split('\n'):
            if not line or line.startswith('#'): continue
            p = line.split('\t')
            if len(p) < 12: continue
            try: ch, pos = p[0].replace('chr',''), int(p[1])
            except ValueError: continue
            rs = p[4]
            rs_set = set(rs.split(','))
            matched = rs_set & set(TARGET.keys())
            if matched:
                rs2 = next(iter(matched))
                if hits[rs2] is None:
                    hits[rs2] = dict(chrom=ch, pos=pos, ref=p[2], alt=p[3], rsids=rs,
                        nearest=p[5], pval=float(p[6]), beta=float(p[8]), sebeta=float(p[9]),
                        af_alt=float(p[10]), exact_match=True)
    return hits, len(merged), total_bytes

if __name__ == '__main__':
    ep = os.environ.get('EP', 'O15_GESTAT_HYPERT')
    t0 = time.time()
    hits, nm, nb = fetch_endpoint(ep)
    print(ep, 'spans', nm, 'bytes', nb, 'sec', round(time.time()-t0,1))
    for rs, h in hits.items():
        print(' ', TARGET[rs]['gene'], rs, h)
