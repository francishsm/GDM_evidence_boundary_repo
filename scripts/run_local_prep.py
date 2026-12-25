# -*- coding: utf-8 -*-
"""
本地数据准备脚本（R70 NUDT5 coloc + R16 mothers 升级）
无第三方依赖，仅需 Python 3.6+。

用法：把本脚本放到两个 .gz 文件所在的文件夹（浏览器"下载"文件夹），
运行:  python run_local_prep.py
结束后把生成的 3 个输出文件发回 WorkBuddy 对话即可。
原始 GWAS 数据不出本机，回传的仅为派生小文件。

输出：
  1. NUDT5_region_extract.tsv   NUDT5 区域±1Mb 全部变异（约1-2万行）
  2. mothers_lead_lookup.tsv    mothers 文件中 11 个 lead SNP 的原始行
  3. local_verify_report.txt    完整性校验与统计报告
"""
import gzip
import hashlib
import os
import sys
import time
import zlib

HERE = os.path.dirname(os.path.abspath(__file__)) or "."
NUDT5_GZ = os.path.join(HERE, "17761_2_NUDT5_NUDT5.txt.gz")
MOTHERS_GZ = os.path.join(HERE, "Birthweight_offspring_mothers2021.gz")

NUDT5_EXPECT = 953206832
MOTHERS_EXPECT = 627675247

# NUDT5 目标区域 chr10，±1Mb 裕量（吸收 GRCh37/38 坐标差）；精确 rsid 对齐在远端完成
NUDT5_CHROM = 10
NUDT5_LO = 11160867
NUDT5_HI = 13360467

# R16 升级所需的 11 个 lead SNP
LEADS = ["rs10758593", "rs2233580", "rs35859536", "rs4148646", "rs10466351",
         "rs10487796", "rs9348441", "rs2882298", "rs6113722", "rs10795945",
         "rs149336329"]


def md5sum(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def get_col(header, names):
    """按候选列名查列索引，找不到返回 None"""
    low = [c.strip().lower() for c in header]
    for n in names:
        if n in low:
            return low.index(n)
    return None


def parse_chrom(s):
    s = s.strip().lower()
    if s.startswith("chr"):
        s = s[3:]
    if s in ("x", "y", "m", "mt"):
        return None
    try:
        return int(s)
    except ValueError:
        return None


def scan_nudt5(report):
    if not os.path.exists(NUDT5_GZ):
        report.append("NUDT5: FILE NOT FOUND -> " + NUDT5_GZ)
        return
    out_path = os.path.join(HERE, "NUDT5_region_extract.tsv")
    n_in_region = 0
    n_total = 0
    t0 = time.time()
    try:
        with gzip.open(NUDT5_GZ, "rt", encoding="utf-8", errors="replace") as fin, \
             open(out_path, "w", encoding="utf-8") as fout:
            header = fin.readline().rstrip("\n").split("\t")
            fout.write("\t".join(header) + "\n")
            i_chrom = get_col(header, ["chrom", "chr"])
            i_pos = get_col(header, ["pos", "position", "bp"])
            if i_chrom is None or i_pos is None:
                report.append("NUDT5: header parse FAIL: " + ",".join(header))
                return
            report.append("NUDT5 header: " + ",".join(header))
            for ln in fin:
                n_total += 1
                if n_total % 5000000 == 0:
                    print("  [NUDT5] %d rows scanned..." % n_total)
                p = ln.rstrip("\n").split("\t")
                ch = parse_chrom(p[i_chrom])
                if ch != NUDT5_CHROM:
                    continue
                try:
                    pos = int(p[i_pos])
                except ValueError:
                    continue
                if NUDT5_LO <= pos <= NUDT5_HI:
                    fout.write(ln if ln.endswith("\n") else ln + "\n")
                    n_in_region += 1
    except (EOFError, gzip.BadGzipFile, zlib.error) as e:
        report.append("NUDT5: GZIP ERROR (文件可能不完整): %r" % (e,))
        return
    dt = time.time() - t0
    report.append("NUDT5: OK - full decompress finished (gzip CRC verified), "
                  "%d rows total, %d rows in chr10:%d-%d, %.1fs" %
                  (n_total, n_in_region, NUDT5_LO, NUDT5_HI, dt))
    report.append("NUDT5 output: NUDT5_region_extract.tsv (%d bytes)" %
                  os.path.getsize(out_path))


def scan_mothers(report):
    if not os.path.exists(MOTHERS_GZ):
        report.append("MOTHERS: FILE NOT FOUND -> " + MOTHERS_GZ)
        return
    out_path = os.path.join(HERE, "mothers_lead_lookup.tsv")
    found = {}
    n_total = 0
    t0 = time.time()
    try:
        with gzip.open(MOTHERS_GZ, "rt", encoding="utf-8", errors="replace") as fin, \
             open(out_path, "w", encoding="utf-8") as fout:
            header = fin.readline().rstrip("\n").split("\t")
            fout.write("\t".join(header) + "\n")
            i_rsid = get_col(header, ["rsids", "rsid", "rs_id", "snpid", "name"])
            if i_rsid is None:
                report.append("MOTHERS: header parse FAIL: " + ",".join(header))
                return
            report.append("MOTHERS header: " + ",".join(header))
            for ln in fin:
                n_total += 1
                if n_total % 5000000 == 0:
                    print("  [MOTHERS] %d rows scanned..." % n_total)
                p = ln.rstrip("\n").split("\t")
                if len(p) <= i_rsid:
                    continue
                toks = p[i_rsid].replace(",", ";").replace(" ", ";").split(";")
                hit = None
                for t in toks:
                    if t in LEADS:
                        hit = t
                        break
                if hit is not None:
                    if hit not in found:
                        found[hit] = 0
                    found[hit] += 1
                    fout.write(ln if ln.endswith("\n") else ln + "\n")
    except (EOFError, gzip.BadGzipFile, zlib.error) as e:
        report.append("MOTHERS: GZIP ERROR (文件可能不完整): %r" % (e,))
        return
    dt = time.time() - t0
    missing = [r for r in LEADS if r not in found]
    report.append("MOTHERS: OK - full decompress finished (gzip CRC verified), "
                  "%d rows total, %d/11 leads found, %.1fs" % (n_total, len(found), dt))
    for r in LEADS:
        report.append("  %s: %s" % (r, ("FOUND x%d" % found[r]) if r in found else "NOT_IN_FILE"))
    report.append("MOTHERS output: mothers_lead_lookup.tsv (%d bytes)" %
                  os.path.getsize(out_path))


def main():
    report = ["=== local_verify_report  %s ===" % time.strftime("%Y-%m-%d %H:%M:%S")]
    # 1) 尺寸与 md5
    for name, gz, expect in (("NUDT5", NUDT5_GZ, NUDT5_EXPECT),
                             ("MOTHERS", MOTHERS_GZ, MOTHERS_EXPECT)):
        if not os.path.exists(gz):
            report.append("%s: FILE NOT FOUND" % name)
            continue
        sz = os.path.getsize(gz)
        t0 = time.time()
        md5 = md5sum(gz)
        report.append("%s: size=%d (expect %d, %s), md5=%s (md5 %.1fs)" %
                      (name, sz, expect, "OK" if sz == expect else "SIZE MISMATCH",
                       md5, time.time() - t0))
    # 2) 全量解压扫描（同时完成 gzip CRC 完整性校验）
    print("Scanning NUDT5 ...")
    scan_nudt5(report)
    print("Scanning mothers ...")
    scan_mothers(report)
    # 3) 报告
    rep_path = os.path.join(HERE, "local_verify_report.txt")
    with open(rep_path, "w", encoding="utf-8") as f:
        f.write("\n".join(report) + "\n")
    print("\n".join(report))
    print("\nDONE. Send back these 3 files:")
    print("  1. NUDT5_region_extract.tsv")
    print("  2. mothers_lead_lookup.tsv")
    print("  3. local_verify_report.txt")


if __name__ == "__main__":
    main()
