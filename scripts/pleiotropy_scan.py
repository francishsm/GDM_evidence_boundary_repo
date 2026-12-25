"""
多效性/安全性扫描：对 11 个 lead 变异在 Open Targets 反查所有关联研究，
按 PMID 去重，提取 diseases(EFO) 与 traitFromSource，归类表型域。
目的：把药物候选从"注释"升级为"实证多效性提示"，服务妊娠期安全性讨论。
严谨性：仅描述关联研究的表型注释，不推断因果关系或副作用；按 PMID 去重避免同一研究多表型虚高。
"""
import urllib.request, json, ssl, time

API = "https://api.platform.opentargets.org/api/v4/graphql"
ctx = ssl.create_default_context()

LEADS = {
    "GLIS3": "9_4292083_G_A", "PAX4": "7_127613496_C_T",
    "SLC30A8": "8_117179236_C_T", "KCNJ11": "11_17393643_C_G",
    "CDKAL1": "6_20680447_T_A", "DGKB": "7_15023805_T_A",
    "PCSK1": "5_96391471_A_G", "FOXA2": "20_22576461_G_A",
    "MTNR1B": "11_92964815_C_T", "NUDT5": "10_12260608_T_C",
    "MYO5C": "15_52295543_G_T",
}


def q(query, variables=None):
    payload = {"query": query}
    if variables:
        payload["variables"] = variables
    for att in range(4):
        try:
            req = urllib.request.Request(API, data=json.dumps(payload).encode(),
                headers={"Content-Type": "application/json", "User-Agent": "research/1.0"})
            return json.loads(urllib.request.urlopen(req, timeout=120, context=ctx).read())
        except Exception as e:
            if att == 3: raise
            time.sleep(3)


def fetch_lead_studies(vid):
    """全量分页取某 lead 的所有关联 credibleSet 的 study 注释（内联参数避免变量类型问题）"""
    allrows = []
    idx = 0
    size = 200
    while True:
        query = '''{ credibleSets(variantIds:["%s"], page:{index:%d,size:%d}){
            count
            rows{ studyId study{ id traitFromSource pubmedId diseases{ id name } } }
          }
        }''' % (vid, idx, size)
        d = q(query)
        if "errors" in d:
            print("  ERR", json.dumps(d["errors"])[:200]); break
        cs = d["data"]["credibleSets"]
        rows = cs["rows"]
        allrows.extend(rows)
        idx += len(rows)
        if idx >= cs["count"] or not rows:
            break
    return allrows


def classify(diseases, trait):
    """按 EFO 名称关键词归类表型域"""
    names = [d["name"].lower() for d in diseases] + [trait.lower()]
    s = " ".join(names)
    cats = []
    preg_kw = ["pregnan", "gestation", "preeclampsia", "eclampsia", "fetal", "maternal",
               "birth", "preterm", "miscarriage", "stillbirth", "placenta", "obstetric", "offspring"]
    glyc_kw = ["diabet", "glucose", "glyc", "insulin", "hba1c", "glycated", "fasting glucose",
               "blood sugar", "metabolic"]
    if any(k in s for k in preg_kw):
        cats.append("pregnancy")
    if any(k in s for k in glyc_kw):
        cats.append("glycemic")
    if not cats:
        cats.append("other")
    return cats


def main():
    result = {}
    for gene, vid in LEADS.items():
        rows = fetch_lead_studies(vid)
        # 按 PMID 去重
        bypmid = {}
        for r in rows:
            s = r["study"] or {}
            pmid = s.get("pubmedId") or s.get("id")
            dis = s.get("diseases") or []
            trait = s.get("traitFromSource") or ""
            cats = classify(dis, trait)
            if pmid not in bypmid:
                bypmid[pmid] = {"trait": trait, "diseases": list({d["name"] for d in dis}), "cats": set(cats)}
            else:
                bypmid[pmid]["cats"].update(cats)
        dom = {"pregnancy": 0, "glycemic": 0, "other": 0}
        preg_traits = []
        for pmid, v in bypmid.items():
            for c in v["cats"]:
                dom[c] += 1
            if "pregnancy" in v["cats"]:
                preg_traits.append((pmid, v["trait"][:60], v["diseases"][:3]))
        result[gene] = {
            "n_studies": len(rows), "n_pmid": len(bypmid), "domains": dom,
            "pregnancy_traits": preg_traits,
        }
        print(f"{gene:8s} studies={len(rows):4d} pmid={len(bypmid):3d} "
              f"preg={dom['pregnancy']:2d} glyc={dom['glycemic']:3d} other={dom['other']:3d}", flush=True)
    json.dump(result, open("pleiotropy_results.json", "w"), indent=2, ensure_ascii=False)
    print("\n写入 pleiotropy_results.json", flush=True)


if __name__ == "__main__":
    main()
