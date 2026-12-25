import urllib.request, os, time, sys
URL="https://zenodo.org/api/records/19532939/files/Non_T2D_GDM.txt.gz/content"
OUT="/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r16/Non_T2D_GDM.txt.gz"
CHUNK=4*1024*1024; WORKERS=3
def head_size():
    req=urllib.request.Request(URL, method='HEAD')
    for k in range(5):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return int(r.headers['Content-Length'])
        except Exception as e:
            time.sleep(2)
    raise RuntimeError('head fail')
SZ=head_size()
print('size',SZ,flush=True)
os.makedirs(OUT+'.parts',exist_ok=True)
jobs=[(i, s, min(s+CHUNK,SZ)-1) for i,s in enumerate(range(0,SZ,CHUNK))]
todo=[j for j in jobs if not os.path.exists(f"{OUT}.parts/{j[0]}.part")]
print('todo',len(todo),flush=True)
from concurrent.futures import ThreadPoolExecutor
def fetch(j):
    idx,s,e=j
    p=f"{OUT}.parts/{idx}.part"
    exp=e-s+1
    for k in range(14):
        try:
            if os.path.exists(p) and os.path.getsize(p)==exp: return True
            req=urllib.request.Request(URL); req.add_header('Range',f'bytes={s}-{e}')
            with urllib.request.urlopen(req,timeout=90) as r:
                data=r.read()
            if len(data)==exp:
                open(p,'wb').write(data); return True
        except Exception as ex:
            time.sleep(1+2*k)
    return False
t0=time.time()
with ThreadPoolExecutor(WORKERS) as ex:
    for n,ok in enumerate(ex.map(fetch,todo)):
        if n%5==0 or n==len(todo)-1:
            el=time.time()-t0
            print(f'{n+1}/{len(todo)} elapsed {el:.0f}s rate {((n+1)*CHUNK/el/1024):.0f}KB/s',flush=True)
        if not ok:
            print('FAILED chunk',n,flush=True); sys.exit(1)
# assemble
with open(OUT,'wb') as f:
    for i,_,_ in jobs:
        f.write(open(f"{OUT}.parts/{i}.part",'rb').read())
print('ASSEMBLED',os.path.getsize(OUT),flush=True)
