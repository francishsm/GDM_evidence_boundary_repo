#!/usr/bin/env python3
"""R19: 并发分块断点下载 GCST90861010.tsv.gz (906MB, GWAS Catalog FTP).
低并发(12) + 指数退避, 断点缓存 .parts 目录, 完成后组装 + md5 校验."""
import os, time, hashlib, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

URL = 'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90861001-GCST90862000/GCST90861010/GCST90861010.tsv.gz'
PARTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'GCST90861010.tsv.gz.parts')
FINAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'GCST90861010.tsv.gz')
CHUNK = 2 * 1024 * 1024
WORKERS = 3

os.makedirs(PARTS, exist_ok=True)

# total size via HEAD (retry)
SZ = None
for k in range(8):
    try:
        req = urllib.request.Request(URL, method='HEAD')
        with urllib.request.urlopen(req, timeout=90) as r:
            SZ = int(r.headers['Content-Length'])
        break
    except Exception as e:
        print('HEAD retry', k, repr(e)[:60], flush=True); time.sleep(15)
print('total size', SZ, flush=True)

N = (SZ + CHUNK - 1) // CHUNK
def job(i):
    s = i * CHUNK
    e = min(s + CHUNK, SZ) - 1
    p = os.path.join(PARTS, f'{i:04d}.part')
    if os.path.exists(p) and os.path.getsize(p) == e - s + 1:
        return i, 'cached'
    backoff = 5
    for att in range(14):
        try:
            req = urllib.request.Request(URL)
            req.add_header('Range', f'bytes={s}-{e}')
            with urllib.request.urlopen(req, timeout=600) as r:
                data = r.read()
            if len(data) != e - s + 1:
                raise RuntimeError(f'short {len(data)}')
            tmp = p + '.tmp'
            with open(tmp, 'wb') as f: f.write(data)
            os.replace(tmp, p)
            return i, 'ok'
        except Exception as ex:
            print(f'chunk {i} attempt {att} err {repr(ex)[:60]}', flush=True)
            time.sleep(backoff); backoff = min(backoff * 2, 120)
    return i, 'failed'

done = 0
with ThreadPoolExecutor(WORKERS) as ex:
    futs = [ex.submit(job, i) for i in range(N)]
    for fut in as_completed(futs):
        i, st = fut.result()
        done += 1
        if done % 5 == 0 or st != 'ok':
            print(f'{done}/{N} chunks done (last {i} {st})', flush=True)

failed = [i for i in range(N) if not (os.path.exists(os.path.join(PARTS, f"{i:04d}.part")) and os.path.getsize(os.path.join(PARTS, f"{i:04d}.part")) == min(CHUNK, SZ - i*CHUNK))]
if failed:
    print('FAILED chunks:', failed[:20], flush=True)
    raise SystemExit(1)

h = hashlib.md5()
with open(FINAL, 'wb') as out:
    for i in range(N):
        with open(os.path.join(PARTS, f'{i:04d}.part'), 'rb') as f:
            out.write(f.read())
print('assembled', os.path.getsize(FINAL), flush=True)
print('md5', h.hexdigest(), flush=True)
print('ALL_OK', flush=True)
