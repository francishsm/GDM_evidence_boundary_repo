# -*- coding: utf-8 -*-
"""R13 fast: pregnancy quantitative-trait lead-level replication via tbi-linear-index
targeted BGZF block download (11 leads x +/-8kb collapsed into few Range requests).
"""
import gzip, hashlib, json, math, os, shutil, struct, time, urllib.request
import pysam

BASE = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
D = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r13"
REPO = "/workspace/GDM_evidence_boundary_repo"
LEADS = json.load(open(f"{REPO}/results/R12_gendip_replication.json"))["leads"]
GRP = "GCST90841001-GCST90842000"
WIN = 8000

TRAITS = [
    ("FPG_EAS", "GCST90841458", "Fasting glucose during pregnancy, East Asian (n=30,188)"),
    ("FPG_EUR", "GCST90841459", "Fasting glucose during pregnancy, European (n=17,810)"),
    ("OGTT1h_EAS", "GCST90841460", "1-hour glucose during pregnancy, East Asian (n=27,346)"),
    ("OGTT1h_EUR", "GCST90841461", "1-hour glucose during pregnancy, European (n=7,736)"),
    ("OGTT2h_EAS", "GCST90841462", "2-hour glucose during pregnancy, East Asian (n=28,368)"),
    ("OGTT2h_EUR", "GCST90841463", "2-hour glucose during pregnancy, European (n=10,784)"),
    ("HbA1c_EAS", "GCST90841464", "HbA1c during pregnancy, East Asian (n=1,586)"),
    ("HbA1c_EUR", "GCST90841465", "HbA1c during pregnancy, European (n=5,377)"),
]


def get(url, s=None, e=None, retries=14):
    for k in range(retries):
        try:
            req = urllib.request.Request(url)
            if s is not None:
                req.add_header("Range", f"bytes={s}-{e}")
            with urllib.request.urlopen(req, timeout=30) as r:
                return r.read()
        except Exception:
            if k == retries - 1:
                raise
            time.sleep(0.6)
    raise RuntimeError("fail")


def parse_tbi(data):
    magic, n_ref, fmt, cs, cb, ce, meta, skip, l_nm = struct.unpack_from('<4siiiiiiii', data, 0)
    names = data[36:36 + l_nm].rstrip(b'\0').decode().split('\0')
    off = 36 + l_nm
    imap = {}
    for i in range(n_ref):
        n_bin, = struct.unpack_from('<i', data, off); off += 4
        for _ in range(n_bin):
            _, nc = struct.unpack_from('<II', data, off); off += 8 + 16 * nc
        ni, = struct.unpack_from('<i', data, off); off += 4
        imap[names[i]] = struct.unpack_from('<' + str(ni) + 'Q', data, off)
        off += 8 * ni
    return imap


def fetch_lead_rows(acc, regions):
    url = f"{BASE}{GRP}/{acc}/harmonised/{acc}.h.tsv.gz"
    tbip = f"{D}/fast_{acc}.tbi"
    valid = False
    if os.path.exists(tbip):
        try:
            _d = gzip.open(tbip, "rb").read()
            valid = _d[:4] == b"TBI\x01"
        except Exception:
            valid = False
    if not valid:
        for _k in range(10):
            _b = get(url + ".tbi")
            if _b[:2] == b"\x1f\x8b":
                try:
                    if gzip.open(__import__("io").BytesIO(_b), "rb").read(4) == b"TBI\x01":
                        open(tbip, "wb").write(_b)
                        valid = True
                        break
                except Exception:
                    pass
            time.sleep(0.8)
    if not valid:
        raise RuntimeError("tbi download failed validation")
    imap = parse_tbi(gzip.open(tbip, "rb").read())
    req = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(req, timeout=30) as r:
        total = int(r.headers["Content-Length"])
    spans = []
    for ch, pos in regions:
        ch = str(ch).replace("chr", "")
        arr = imap.get(ch)
        if arr is None:
            continue
        a = max(0, (pos - WIN) // 16384)
        b = min(len(arr) - 1, (pos + WIN) // 16384)
        v0, v1 = arr[a], (arr[b + 1] if b + 1 < len(arr) else 0)
        p0 = v0 >> 16
        p1 = ((v1 >> 16) + 65536) if v1 > 0 else total
        spans.append((p0, p1))
    merged = [(0, 65536)]
    for p0, p1 in sorted(spans):
        p0, p1 = max(0, p0), min(total, max(p1, p0 + 65536))
        if merged and p0 <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], p1))
        else:
            merged.append((p0, p1))
    sparse = f"{D}/fast_{acc}.gz"
    shutil.copyfile(tbip, sparse + ".tbi")
    with open(sparse, "wb") as f:
        f.truncate(total)
        for p0, p1 in merged:
            f.seek(p0)
            f.write(get(url, p0, p1 - 1))
    tb = pysam.TabixFile(sparse)
    hits = {}
    for ch, pos in regions:
        ch = str(ch).replace("chr", "")
        try:
            rows = [l.split("\t") for l in tb.fetch(ch, pos - WIN, pos + WIN)]
        except ValueError:
            rows = []
        for p in rows:
            if p[8] in REGION_RS or (p[1].isdigit() and abs(int(p[1]) - pos) <= 200):
                hits.setdefault(p[8], []).append(p)
    tb.close()
    return hits, sum(b - a for a, b in merged), total


REGION_RS = {l["rsid"] for l in LEADS}


def align(rec, ea, oa):
    if rec["ea"] == ea and rec["oa"] == oa:
        return 1
    if rec["ea"] == oa and rec["oa"] == ea:
        return -1
    return None


def main():
    regions = [(str(l["chr"]), int(l["pos"])) for l in LEADS]
    out = {"question": "Do 11 Chinese GDM leads replicate in GenDiP ancestry-specific pregnancy quantitative glycaemic traits (FPG/1hG/2hG/HbA1c x EAS/EUR)?",
           "method": "tbi linear-index targeted BGZF block fetch, +/-8 kb around each lead; allele-aligned beta; z_diff vs Gu2025 for ancestry-matched EAS",
           "traits": {}, "leads": []}
    cache = {}
    for name, acc, desc in TRAITS:
        try:
            hits, dl, total = fetch_lead_rows(acc, regions)
            cache[name] = hits
            out["traits"][name] = dict(acc=acc, desc=desc, bytes_downloaded=dl, total_bytes=total,
                                       n_lead_hits=len([1 for r in hits.values() for p in r if p[8] in REGION_RS]))
            print("OK", name, "dl", dl, "hits", out["traits"][name]["n_lead_hits"], flush=True)
        except Exception as e:
            print("FAIL", name, str(e)[:120], flush=True)
            out["traits"][name] = dict(acc=acc, desc=desc, error=str(e)[:200])
            cache[name] = {}
    for l in LEADS:
        g, rs, ch, pos = l["gene"], l["rsid"], str(l["chr"]), int(l["pos"])
        d = l["discovery"]
        row = dict(gene=g, rsid=rs, chr=ch, pos=pos, discovery=d, traits={})
        for name, acc, desc in TRAITS:
            cand = [p for p in cache.get(name, {}).get(rs, []) if p[8] == rs]
            if not cand:
                row["traits"][name] = {"status": "lead_not_found"}
                continue
            p = cand[0]
            rec = dict(chrom=p[0], pos=int(p[1]), ea=p[2].upper(), oa=p[3].upper(),
                       beta=float(p[4]), se=float(p[5]), eaf=float(p[6]), p=float(p[7]), rs=p[8])
            sign = align(rec, d["ea"], d["oa"])
            if sign is None:
                row["traits"][name] = {"status": "allele_mismatch", "rec": rec}
                continue
            z_diff = abs(d["beta"] - sign * rec["beta"]) / math.sqrt(d["se"]**2 + rec["se"]**2)
            row["traits"][name] = {"status": "OK", "sign": sign, "beta_aligned": sign * rec["beta"],
                "se": rec["se"], "eaf": rec["eaf"], "p": rec["p"],
                "same_direction": (sign * rec["beta"] > 0) == (d["beta"] > 0),
                "nominal_p_lt_05": rec["p"] < 0.05, "gws_p_lt_5e8": rec["p"] < 5e-8,
                "z_diff_vs_Gu": z_diff}
        out["leads"].append(row)
    json.dump(out, open(f"{D}/R13_pregnancy_qt.json", "w"), indent=1, ensure_ascii=False)
    for name, acc, desc in TRAITS:
        ok = [r["traits"][name] for r in out["leads"] if r["traits"][name].get("status") == "OK"]
        if ok:
            print(name, "eval", len(ok), "dir", sum(x["same_direction"] for x in ok),
                  "nom", sum(x["nominal_p_lt_05"] for x in ok), "gws", sum(x["gws_p_lt_5e8"] for x in ok),
                  "mean_zdiff", round(sum(x["z_diff_vs_Gu"] for x in ok)/len(ok), 3), flush=True)


if __name__ == "__main__":
    main()
