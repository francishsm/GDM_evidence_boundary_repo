# -*- coding: utf-8 -*-
"""R13 sparse BGZF/tabix fetcher: download only the physical BGZF blocks
covering requested genomic windows, using the .tbi linear index (ioff).
Creates a sparse local file at true physical offsets so pysam.TabixFile works.
"""
import gzip, os, struct, time, urllib.request

BASE = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"


def http_get(url, start=None, end=None, retries=8):
    for k in range(retries):
        try:
            req = urllib.request.Request(url)
            if start is not None:
                req.add_header("Range", f"bytes={start}-{end}")
            with urllib.request.urlopen(req, timeout=45) as r:
                return r.read(), int(r.headers.get("Content-Length", 0)), r.status
        except Exception as e:
            if k == retries - 1:
                raise
            time.sleep(0.8 * (k + 1))
    raise RuntimeError("unreachable")


def parse_tbi(data):
    magic, n_ref, fmt, seq_col, beg_col, end_col, meta, skip, l_nm = struct.unpack_from('<4siiiiiiii', data, 0)
    assert magic == b'TBI\x01', magic
    names = data[36:36 + l_nm].rstrip(b'\0').decode().split('\0')
    off = 36 + l_nm
    ioff_map = {}
    for i in range(n_ref):
        n_bin, = struct.unpack_from('<i', data, off); off += 4
        for _ in range(n_bin):
            _, n_chunk = struct.unpack_from('<II', data, off); off += 8 + 16 * n_chunk
        n_intv, = struct.unpack_from('<i', data, off); off += 4
        ioff_map[names[i]] = struct.unpack_from('<' + str(n_intv) + 'Q', data, off)
        off += 8 * n_intv
    return ioff_map


def fetch_regions(acc, grp, regions, win=250000, prefix="R13"):
    """regions: list of (chrom, pos_approx_GRCh38_or_37) -> returns pysam.TabixFile fetch iterator per region."""
    import pysam
    d = f"/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r13/{prefix}_{acc}"
    url = f"{BASE}{grp}/{acc}/harmonised/{acc}.h.tsv.gz"
    tbi_url = url + ".tbi"
    tbi_path = d + ".tbi"
    if not os.path.exists(tbi_path):
        b, _, _ = http_get(tbi_url)
        open(tbi_path, "wb").write(b)
    ioff_map = parse_tbi(gzip.open(tbi_path, "rb").read())
    # HEAD for file size
    req = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(req, timeout=60) as r:
        total = int(r.headers["Content-Length"])

    spans = []
    for ch, pos in regions:
        ch = str(ch).replace("chr", "")
        arr = ioff_map.get(ch)
        if arr is None:
            continue
        a = max(0, (pos - win) // 16384)
        b = min(len(arr) - 1, (pos + win) // 16384)
        v0 = arr[a]
        v1 = arr[b + 1] if b + 1 < len(arr) else 0
        p0 = v0 >> 16
        p1 = (v1 >> 16) if v1 > 0 else total
        spans.append((p0, min(p1, total), ch, pos - win, pos + win))
    # merge physical spans with small padding; always include first BGZF block for htslib format detection
    merged = [(0, min(total, 131072))]
    for p0, p1, *_ in sorted(spans):
        p0 = max(0, p0 - 65536)
        p1 = min(total, p1 + 65536)
        if merged and p0 <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], p1))
        else:
            merged.append((p0, p1))
    sparse = d + ".sparse.gz"
    import shutil
    shutil.copyfile(tbi_path, sparse + ".tbi")
    if os.path.exists(sparse):
        os.remove(sparse)
    with open(sparse, "wb") as f:
        f.truncate(total)
        for p0, p1 in merged:
            blob, _, _ = http_get(url, p0, p1 - 1)
            f.seek(p0)
            f.write(blob)
    tb = pysam.TabixFile(sparse)
    out = {}
    for ch, pos in regions:
        ch = str(ch).replace("chr", "")
        key = (ch, pos)
        try:
            rows = [l.split("\t") for l in tb.fetch(ch, max(0, pos - win), pos + win)]
        except ValueError:
            rows = []
        out[key] = rows
    tb.close()
    return out, merged, total
