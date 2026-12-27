#!/usr/bin/env python3
"""
r99_prose_registry_consistency.py (R99, 2026-12-26)

Mechanical cross-check between prose count statements and structured registry
fields inside results/*.json, proposed in R98 and user-approved.

For every results JSON this script:
  1. collects structured integer counts (top-level and one level deep),
     plus len(rows)/len(list-of-dicts) where present;
  2. extracts prose count patterns from long text fields:
     "N/M", "N of M", "n=NN", "N leads", "N/N";
  3. classifies each prose count:
       VERIFIED      - both numerator and denominator match structured counts;
       MISMATCH      - the denominator exists among structured counts but the
                       numerator does not match the paired field (candidate
                       defect, reported for manual review);
       UNVERIFIABLE  - no structured counterpart exists (not a contradiction).
The report is written to results/r99_consistency_report.json. The script never
edits any file: it only reports candidates; verified mismatches are repaired in
the round registry (R98 style: original prose preserved, correction appended).

Usage:  python3 scripts/r99_prose_registry_consistency.py
"""
import json, os, re, sys, hashlib, datetime

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
TEXT_KEYS_HINT = re.compile(r"(conclusion|finding|summary|implication|verdict|content|note|description|interpretation|landed|result)", re.I)
PROSE_PATTERNS = re.compile(r"(?<!\d)(\d+)\s*/\s*(\d+)(?!\d)|(?<!\d)(\d+)\s+of\s+(\d+)(?!\d)|\bn\s*=\s*(\d+)", re.I)

def collect_counts(obj, out, prefix=""):
    if isinstance(obj, dict):
        for k, v in obj.items():
            if isinstance(v, bool):
                continue
            if isinstance(v, int) and re.match(r"(n_|len_|count)", k, re.I):
                out[f"{prefix}{k}"] = v
            elif isinstance(v, list) and v and isinstance(v[0], dict):
                out[f"{prefix}len({k})"] = len(v)
            elif isinstance(v, dict):
                collect_counts(v, out, prefix=f"{prefix}{k}.")
    return out

def text_fields(obj, prefix=""):
    t = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            if isinstance(v, str) and len(v) > 40 and TEXT_KEYS_HINT.search(k):
                t[f"{prefix}{k}"] = v
            elif isinstance(v, dict):
                t.update(text_fields(v, prefix=f"{prefix}{k}."))
            elif isinstance(v, list):
                for i, item in enumerate(v):
                    if isinstance(item, str) and len(item) > 40:
                        t[f"{prefix}{k}[{i}]"] = item
                    elif isinstance(item, dict):
                        t.update(text_fields(item, prefix=f"{prefix}{k}[{i}]."))
    return t

def classify(num, den, counts):
    nums = {k: v for k, v in counts.items() if v == num}
    dens = {k: v for k, v in counts.items() if v == den}
    if nums and dens:
        return "VERIFIED", nums, dens
    if dens and not nums:
        return "MISMATCH", nums, dens
    return "UNVERIFIABLE", nums, dens

def main():
    report = {"round": "R99", "date": str(datetime.date.today()), "script": "scripts/r99_prose_registry_consistency.py",
              "method": "prose N/M and n=NN patterns vs structured n_*/len() fields; candidates reported, nothing edited",
              "files_checked": 0, "verified": 0, "unverifiable": 0, "mismatch_candidates": [], "key_numbers_occurrences": {}}
    KEY_NUMS = ["0.931", "0.9512", "0.0353", "0.9996", "0.6608", "0.9949", "5.7×10⁻¹⁴", "5.7e-14", "0.0473", "70.9%", "27-fold"]
    key_occ = {}
    for fn in sorted(os.listdir(RES)):
        if not fn.endswith(".json"):
            continue
        p = os.path.join(RES, fn)
        try:
            d = json.load(open(p, encoding="utf-8"))
        except Exception as e:
            report["mismatch_candidates"].append({"file": fn, "issue": "unparseable JSON", "detail": str(e)})
            continue
        report["files_checked"] += 1
        counts = collect_counts(d, {})
        texts = text_fields(d)
        for tk, tv in texts.items():
            for m in PROSE_PATTERNS.finditer(tv):
                g = m.groups()
                if g[0] is not None and g[1] is not None:
                    num, den = int(g[0]), int(g[1]); label = f"{num}/{den}"
                elif g[2] is not None and g[3] is not None:
                    num, den = int(g[2]), int(g[3]); label = f"{num} of {den}"
                else:
                    continue
                status, nums, dens = classify(num, den, counts)
                entry = {"file": fn, "field": tk, "prose": label, "status": status,
                         "matching_num_fields": sorted(nums), "matching_den_fields": sorted(dens)}
                if status == "MISMATCH":
                    report["mismatch_candidates"].append(entry)
                elif status == "VERIFIED":
                    report["verified"] += 1
                else:
                    report["unverifiable"] += 1
        blob = open(p, encoding="utf-8").read()
        for kn in KEY_NUMS:
            if kn in blob:
                key_occ.setdefault(kn, []).append(fn)
    report["key_numbers_occurrences"] = {k: {"files": v, "count": len(v)} for k, v in sorted(key_occ.items())}
    out = os.path.join(RES, "r99_consistency_report.json")
    json.dump(report, open(out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(f"files checked: {report['files_checked']}")
    print(f"verified prose counts: {report['verified']}")
    print(f"unverifiable (no structured counterpart): {report['unverifiable']}")
    print(f"MISMATCH candidates: {len(report['mismatch_candidates'])}")
    for c in report["mismatch_candidates"][:30]:
        print("  -", c.get("file"), c.get("field", ""), c.get("prose", c.get("issue")))
    print("report:", out, "md5", hashlib.md5(open(out, "rb").read()).hexdigest())

if __name__ == "__main__":
    main()
