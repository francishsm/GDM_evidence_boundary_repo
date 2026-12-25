# -*- coding: utf-8 -*-
"""第十一轮 R4/⑧：引入两个全新独立表达数据源
1) Human Protein Atlas single-cell type RNA (nCPM) —— 滋养层细胞定量
2) GTEx v8 sample-level TPM (54 tissues) —— 代谢相关组织定量
对 11 个 lead 基因做真实定量，绕开 CELLxGENE Census S3 超时。
"""
import json, re, time, urllib.request, urllib.parse, statistics, os
from bs4 import BeautifulSoup

D = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
GENES = ['GLIS3','PAX4','SLC30A8','KCNJ11','MTNR1B','DGKB','CDKAL1','PCSK1','FOXA2','NUDT5','MYO5C']

def get(url, timeout=45, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent':'Mozilla/5.0'})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode('utf-8', 'ignore')
        except Exception as e:
            if k == tries-1: raise
            time.sleep(1.0*(k+1))

# 1) Ensembl REST: gene symbol -> Ensembl ID (GRCh38)
ens = {}
for g in GENES:
    try:
        txt = get(f'https://rest.ensembl.org/lookup/symbol/homo_sapiens/{g}?content-type=application/json', timeout=25)
        ens[g] = json.loads(txt)['id']
    except Exception as e:
        print('ENS ERR', g, e, flush=True)
    time.sleep(0.15)
print('ENS:', ens, flush=True)

# 2) HPA single-cell type nCPM
hpa = {}
for g, eid in ens.items():
    try:
        html = get(f'https://www.proteinatlas.org/{eid}/single+cell', timeout=50)
        pairs = re.findall(r'"label":"([^"]+)","legend":"([^"]+)","value":"([0-9.]+)"', html)
        cell = {lab: float(val) for lab, leg, val in pairs}
        hpa[g] = {
            'n_cell_types': len(cell),
            'Trophoblast_cells_nCPM': cell.get('Trophoblast cells'),
            'Pancreatic_islet_cells_nCPM': cell.get('Pancreatic islet cells'),
            'Endocrine_cells_nCPM': None,
            'top5': sorted(cell.items(), key=lambda x: -x[1])[:5],
            'all': cell,
        }
        # specificity & tau from page text
        m_spec = re.search(r'Single cell type specificity[^<]*</[^>]+>\s*<[^>]+>([^<]+)', html)
        hpa[g]['specificity'] = m_spec.group(1).strip() if m_spec else None
        print(f'HPA {g:9s} troph={cell.get("Trophoblast cells")} islet={cell.get("Pancreatic islet cells")} n={len(cell)}', flush=True)
    except Exception as e:
        print('HPA ERR', g, e, flush=True)
    time.sleep(0.3)

# 3) GTEx v8 tissue TPM (sample-level, median per tissue)
KEY_TISSUES = ['Pancreas','Adipose_Subcutaneous','Adipose_Visceral_Omentum','Liver',
               'Uterus','Whole_Blood','Muscle_Skeletal','Thyroid','Esophagus_Mucosa',
               'Small_Intestine_Terminal_Ileum','Stomach','Spleen','Lung','Heart_Left_Ventricle']
gtex = {}
for g, eid in ens.items():
    # geneSearch needs versioned gencodeId; get via geneSearch
    try:
        js = json.loads(get(f'https://gtexportal.org/api/v2/reference/geneSearch?geneId={g}', timeout=30))
        gid = js['data'][0]['gencodeId']
    except Exception as e:
        print('GTEx gid ERR', g, e, flush=True); continue
    per_tissue = {}
    ok = False
    for attempt in range(3):
        try:
            js = json.loads(get(f'https://gtexportal.org/api/v2/expression/geneExpression?gencodeId={urllib.parse.quote(gid)}&datasetId=gtex_v8&itemsPerPage=100', timeout=55))
            for rec in js.get('data', []):
                vals = rec.get('data', [])
                if vals:
                    per_tissue[rec['tissueSiteDetailId']] = {
                        'median_TPM': round(statistics.median(vals), 3),
                        'mean_TPM': round(statistics.mean(vals), 3),
                        'n_samples': len(vals),
                    }
            ok = True
            break
        except Exception as e:
            print('GTEx expr retry', g, attempt, e, flush=True)
            time.sleep(1.5)
    if ok:
        gtex[g] = {'gencodeId': gid, 'n_tissues': len(per_tissue),
                   'key_tissues': {t: per_tissue.get(t) for t in KEY_TISSUES},
                   'top5': sorted([(t, v['median_TPM']) for t, v in per_tissue.items()], key=lambda x:-x[1])[:5],
                   'all': per_tissue}
        print(f'GTEx {g:9s} n_tissues={len(per_tissue)} pancreas={per_tissue.get("Pancreas",{}).get("median_TPM")} adi={per_tissue.get("Adipose_Subcutaneous",{}).get("median_TPM")}', flush=True)
    time.sleep(0.3)

res = {
    '数据来源': 'Human Protein Atlas single-cell type RNA (nCPM, 2026-12-22) + GTEx v8 sample-level TPM (54 tissues)',
    '目的': '修复R4/⑧：绕开CELLxGENE Census S3超时，以两个完全独立公开表达数据库对11个lead基因做真实定量',
    'ensembl_ids': ens,
    'hpa_single_cell': hpa,
    'gtex_tissue': gtex,
}
json.dump(res, open(f'{D}/R11_hpa_gtex_expression.json','w'), ensure_ascii=False, indent=1)
print('DONE hpa=', len(hpa), 'gtex=', len(gtex), flush=True)
