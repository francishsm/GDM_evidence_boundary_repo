#!/usr/bin/env python3
"""R95: insert Figure 2 evidence-routing decision diagram into Methods Paper Section 4.6 and add cross-reference."""
import json, subprocess, os, hashlib, zipfile, re

ED = "/root/.codebuddy/plugins/cache/workbuddy-docx/workbuddy-docx/--WORKBUDDY_BUILD_VERSION-/scripts/wb/local/edsdk.py"
ART = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000"
METHOD = "/workspace/方法学论文_英文投稿版.docx"

def call(tool, args):
    fp = os.path.join(ART, "_r95_call.json")
    with open(fp, "w", encoding="utf-8") as f:
        json.dump(args, f, ensure_ascii=False)
    r = subprocess.check_output(["python3", ED, "call", tool, "--json-file", fp], text=True).strip()
    print(f"[{tool}] {r[:200]}")
    return r

def parse_idx(s):
    m = re.search(r"\{.*\}", s, re.S)
    d = json.loads(m.group(0))
    return d.get("next_index", d.get("position", d.get("last_edit_index")))

def text_of(p):
    x = zipfile.ZipFile(p).read("word/document.xml").decode("utf-8")
    return "".join(re.findall(r"<w:t[^>]*>(.*?)</w:t>", x, re.S))

call("open_file", {"file_path": METHOD, "wait": True})

f = call("doc_find", {"file_id": METHOD, "text": "without degrading standards."})
d = json.loads(re.search(r"\{.*\}", f, re.S).group(0))
loc = (d.get("locations") or d.get("matches") or [d])[0]
idx = loc["end"]
print("anchor end:", idx)

cap = ("Figure 2. Two-step evidence-routing decision separating same-cohort internal consistency from "
       "independent cross-framework replication (R94/R95). Step 1 asks whether the two summary datasets "
       "share an underlying cohort/framework; if yes, a pre-registered lead x phenotype fingerprint "
       "(Liu 2026, 11 leads x 5 traits = 55 allele-aligned pairs) is admissible only for data harmonisation "
       "and pathway directionality, never for replication, causal claims or an 11 x 110 Bonferroni test, "
       "and does not raise the evidence grade. If no, Step 2 requires the full paired region, a documented "
       "dual-trait signal-presence check, symmetric/trait-balanced selection and p12 prior sensitivity "
       "(plus susie_rss when LD matters); failing these excludes lead-centred or signal-absence artifacts "
       "(W4 PP.H4=0.951; GLIS3 CS-intersection 0.9996 with min GWAS P=0.013), whereas passing permits an "
       "independent-replication claim (e.g. GenDiP) and a grade A/B upgrade.")
idx = parse_idx(call("doc_insert_paragraph_with_text", {"file_id": METHOD, "idx": idx, "text": cap}))
idx = parse_idx(call("doc_insert_image", {"file_id": METHOD, "idx": idx,
        "image_path": "/workspace/证据分流决策图_SameCohortVsReplication_R95.png", "w": 660, "h": 363}))

# cross-reference in the R93 same-cohort fingerprint paragraph
r = call("doc_find_and_replace", {"file_id": METHOD,
        "old_text": "Operational boundary: use same-cohort fingerprints to verify data harmonisation and pathway directionality, and reserve cross-framework cohorts (e.g. GenDiP) for replication claims.",
        "new_text": "Operational boundary (formalised as the two-step decision rule in Figure 2): use same-cohort fingerprints to verify data harmonisation and pathway directionality, and reserve cross-framework cohorts (e.g. GenDiP) for replication claims."})
assert "error" not in r.lower(), r

call("save_file", {"file_id": METHOD, "file_path": METHOD})
call("close_file", {"file_id": METHOD, "force": True})

z = zipfile.ZipFile(METHOD)
t = text_of(METHOD)
media = [n for n in z.namelist() if n.startswith("word/media/") and not n.endswith("/")]
print("=== VERIFY ===")
print("md5", hashlib.md5(open(METHOD, "rb").read()).hexdigest(), "chars", len(t), "media", media)
for k in ["Figure 1.", "Figure 2.", "two-step decision rule in Figure 2", "Same-cohort phenotype fingerprint", "11 x 110 Bonferroni", "0.951", "0.9996"]:
    print(" ", k, t.count(k))
