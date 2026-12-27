#!/usr/bin/env python3
"""Fine-grained Range downloader: split each missing 19MB part into 2MB subchunks
so a dropped connection never resets the whole part. Resume + md5 verify."""
import concurrent.futures as cf, hashlib, os, subprocess, time, urllib.request

BASE = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90837001-GCST90838000"
DIR = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r106_liu34"
ACCS = ["GCST90837213","GCST90837214","GCST90837215","GCST90837216","GCST90837217","GCST90837218","GCST90837219","GCST90837220","GCST90837221","GCST90837222","GCST90837225","GCST90837226","GCST90837227","GCST90837228","GCST90837229","GCST90837230","GCST90837231","GCST90837232","GCST90837233","GCST90837234","GCST90837235","GCST90837236","GCST90837237","GCST90837238","GCST90837239","GCST90837240","GCST90837242","GCST90837244","GCST90837245"]
NCHUNK = 8
SUB = 2_000_000


def head_len(url):
    for att in range(8):
        try:
            req = urllib.request.Request(url, method="HEAD")
            with urllib.request.urlopen(req, timeout=30) as r:
                return int(r.headers["Content-Length"])
        except Exception:
            if att == 7:
                raise
            time.sleep(5)


def fetch_sub(args):
    url, s, e, path, want = args
    for att in range(10):
        if os.path.exists(path) and os.path.getsize(path) == want:
            return path
        subprocess.run(["curl", "-s", "--http1.1", "--fail", "--max-time", "300",
                        "-r", f"{s}-{e}", "-o", path, url])
        if os.path.exists(path) and os.path.getsize(path) == want:
            return path
        time.sleep(2 + att)
    raise RuntimeError(f"subchunk failed: {os.path.basename(path)}")


def main():
    jobs = []
    meta = {}
    for acc in ACCS:
        url = f"{BASE}/{acc}/{acc}.tsv.gz"
        total = head_len(url)
        step = (total + NCHUNK - 1) // NCHUNK
        parts = []
        for i in range(NCHUNK):
            s = i * step
            e = min(total - 1, (i + 1) * step - 1)
            p = f"{DIR}/{acc}.part{i:02d}"
            want = e - s + 1
            parts.append((s, e, p, want))
            if not (os.path.exists(p) and os.path.getsize(p) == want):
                subdir = f"{DIR}/.sub_{acc}_{i:02d}"
                os.makedirs(subdir, exist_ok=True)
                pos = s
                idx = 0
                while pos <= e:
                    se = min(e, pos + SUB - 1)
                    sp = f"{subdir}/sub{idx:03d}"
                    jobs.append((url, pos, se, sp, se - pos + 1))
                    pos = se + 1
                    idx += 1
        meta[acc] = (total, parts)
    print(f"TOTAL subchunks to fetch: {len(jobs)}", flush=True)
    with cf.ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(fetch_sub, jobs))
    print("SUBCHUNKS DONE, assembling...", flush=True)
    for acc in ACCS:
        total, parts = meta[acc]
        for s, e, p, want in parts:
            if os.path.exists(p) and os.path.getsize(p) == want:
                continue
            subdir = f"{DIR}/.sub_{acc}_{os.path.basename(p).split('part')[1].split('.')[0]}"
            subs = sorted(f for f in os.listdir(subdir) if f.startswith("sub"))
            with open(p, "wb") as fo:
                for sf in subs:
                    with open(os.path.join(subdir, sf), "rb") as fi:
                        while True:
                            b = fi.read(1 << 20)
                            if not b:
                                break
                            fo.write(b)
            assert os.path.getsize(p) == want, f"{p} size {os.path.getsize(p)} != {want}"
        out = f"{DIR}/{acc}.tsv.gz"
        with open(out, "wb") as fo:
            for _, _, p, _ in parts:
                with open(p, "rb") as fi:
                    while True:
                        b = fi.read(1 << 20)
                        if not b:
                            break
                        fo.write(b)
        md5file = f"{DIR}/{acc}.md5.txt"
        if not os.path.exists(md5file):
            subprocess.run(["curl", "-s", "--http1.1", "-o", md5file,
                            f"{BASE}/{acc}/md5sum.txt"], check=True)
        expect = open(md5file).read().split()[0]
        h = hashlib.md5()
        with open(out, "rb") as fi:
            for b in iter(lambda: fi.read(1 << 20), b""):
                h.update(b)
        got = h.hexdigest()
        ok = (got == expect) and (os.path.getsize(out) == total)
        print(f"{acc}: size={os.path.getsize(out)}/{total} md5={'OK' if ok else 'MISMATCH'} "
              f"({got} vs {expect})", flush=True)
        if ok:
            for _, _, p, _ in parts:
                if os.path.exists(p):
                    os.remove(p)
    print("FINE_DONE", flush=True)


if __name__ == "__main__":
    main()
