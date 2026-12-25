# -*- coding: utf-8 -*-
"""通用 256KB Range 分块并发下载（规避长连接中断）。
用法: python3 dl_ranged.py <URL> <TOTAL_BYTES> <OUT_FILE> [WORKERS]
"""
import os,sys,time,concurrent.futures,urllib.request
URL=sys.argv[1]; TOTAL=int(sys.argv[2]); OUT=sys.argv[3]
WORKERS=int(sys.argv[4]) if len(sys.argv)>4 else 6
CH=262144
WDIR=OUT+".chunks"
os.makedirs(WDIR,exist_ok=True)
nchunks=(TOTAL+CH-1)//CH

def fetch(i):
    path=f"{WDIR}/c_{i:04d}.bin"
    want=min(CH,TOTAL-i*CH)
    if os.path.exists(path) and os.path.getsize(path)==want:
        return i,True
    s=i*CH; e=s+want-1
    for attempt in range(8):
        try:
            req=urllib.request.Request(URL,headers={'Range':f'bytes={s}-{e}','User-Agent':'Mozilla/5.0'})
            with urllib.request.urlopen(req,timeout=40) as r:
                data=r.read()
            if len(data)==want:
                with open(path,'wb') as f: f.write(data)
                return i,True
        except Exception:
            pass
        time.sleep(0.4*(attempt+1))
    return i,False

done=0; fail=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as ex:
    futs=[ex.submit(fetch,i) for i in range(nchunks)]
    for k,f in enumerate(concurrent.futures.as_completed(futs),1):
        i,ok=f.result()
        if ok: done+=1
        else: fail.append(i)
        if k%60==0: print(f"progress {k}/{nchunks} ok={done} fail={len(fail)}",flush=True)
for rnd in range(3):
    if not fail: break
    nxt=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for i,ok in ex.map(fetch,fail):
            if not ok: nxt.append(i)
    print(f"retry{rnd} remaining={len(nxt)}",flush=True)
    fail=nxt
print("PASS fail=",len(fail),flush=True)
if not fail:
    with open(OUT,'wb') as fo:
        for i in range(nchunks):
            fo.write(open(f"{WDIR}/c_{i:04d}.bin",'rb').read())
    print("ASSEMBLED",os.path.getsize(OUT),flush=True)
