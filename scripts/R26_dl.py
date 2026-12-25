#!/usr/bin/env python3
"""R26: 并发分块断点下载 GCST90861011-14 (妊娠血糖四性状多祖先 meta)."""
import os, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

ACC = sys.argv[1]
BASE = 'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90861001-GCST90862000'
URL = f'{BASE}/{ACC}/{ACC}.tsv.gz'
OUT = f'/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r26/{ACC}.tsv.gz'
PARTS = OUT + '.parts'
CHUNK = 4 * 1024 * 1024
WORKERS = 6
os.makedirs(PARTS, exist_ok=True)

SZ = None
for k in range(8):
    try:
        req = urllib.request.Request(URL, method='HEAD')
        with urllib.request.urlopen(req, timeout=90) as r:
            SZ = int(r.headers['Content-Length'])
        break
    except Exception as e:
        print('HEAD retry', k, repr(e)[:60], flush=True); time.sleep(10)
print(ACC, 'total size', SZ, flush=True)
N = (SZ + CHUNK - 1) // CHUNK

def job(i):
    s = i * CHUNK; e = min(s + CHUNK, SZ) - 1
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
            if len(data) != e - s + 1: raise RuntimeError(f'short {len(data)}')
            tmp = p + '.tmp'
            with open(tmp, 'wb') as f: f.write(data)
            os.replace(tmp, p)
            return i, 'ok'
        except Exception as ex:
            print(f'{ACC} chunk {i} att {att} err {repr(ex)[:60]}', flush=True)
            time.sleep(backoff); backoff = min(backoff * 2, 120)
    return i, 'failed'

done = 0
with ThreadPoolExecutor(WORKERS) as ex:
    futs = [ex.submit(job, i) for i in range(N)]
    for fut in as_completed(futs):
        i, st = fut.result(); done += 1
        if done % 10 == 0 or st != 'ok':
            print(f'{ACC} {done}/{N} (last {i} {st})', flush=True)

# 组装
if os.path.exists(OUT) and os.path.getsize(OUT) == SZ:
    print(ACC, 'ALREADY ASSEMBLED', flush=True)
else:
    with open(OUT + '.tmp', 'wb') as f:
        for i in range(N):
            with open(os.path.join(PARTS, f'{i:04d}.part'), 'rb') as pf:
                f.write(pf.read())
    os.replace(OUT + '.tmp', OUT)
print(ACC, 'ASSEMBLED', os.path.getsize(OUT), flush=True)
