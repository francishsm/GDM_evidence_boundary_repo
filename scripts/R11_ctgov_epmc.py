# -*- coding: utf-8 -*-
"""第十一轮 R5/R6：
R5: Europe PMC 实时重查主稿30条参考文献PMID，锁定2026-12-22快照
R6: ClinicalTrials.gov API v2 外部注册试验计数，检验与内部转化排序的Spearman相关（外部效度）
"""
import json, re, time, urllib.request, urllib.parse
from scipy.stats import spearmanr

D = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
DOCX = '/workspace/投稿稿件_Frontiers英文稿_审稿终版.docx'
GENES = ['GLIS3','PAX4','SLC30A8','KCNJ11','MTNR1B','DGKB','CDKAL1','PCSK1','FOXA2','NUDT5','MYO5C']

def get(url, timeout=40, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent':'Mozilla/5.0'})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode('utf-8','ignore'))
        except Exception as e:
            if k == tries-1: raise
            time.sleep(1.0*(k+1))

# ---- R5: PMID recheck ----
from docx import Document
d = Document(DOCX)
refs = []
for p in d.paragraphs:
    t = p.text.strip()
    m = re.match(r'^\[(\d+)\]\s+(.+)', t)
    if m:
        refs.append((int(m.group(1)), m.group(2)))
pmid_rows = []
for num, text in refs:
    pm = re.search(r'PMID:\s*(\d+)', text)
    if not pm:
        pmid_rows.append({'ref':num,'pmid':None,'status':'no_pmid','title':text[:120]})
        continue
    pmid = pm.group(1)
    try:
        js = get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:{pmid}&format=json&resultType=core', timeout=35)
        rs = js.get('resultList',{}).get('result',[])
        if rs:
            r = rs[0]
            pmid_rows.append({'ref':num,'pmid':pmid,'status':'verified',
                              'title':r.get('title','')[:140],'journal':r.get('journalTitle'),
                              'pubYear':r.get('pubYear'),'doi':r.get('doi'),
                              'citedBy':r.get('citedByCount')})
        else:
            pmid_rows.append({'ref':num,'pmid':pmid,'status':'NOT_FOUND','title':text[:120]})
    except Exception as e:
        pmid_rows.append({'ref':num,'pmid':pmid,'status':'ERR','err':str(e)[:100]})
    time.sleep(0.15)
n_ver = sum(1 for r in pmid_rows if r['status']=='verified')
r5 = {'snapshot_date':'2026-12-22','n_refs':len(refs),'n_with_pmid':sum(1 for r in pmid_rows if r['pmid']),
      'n_verified':n_ver,'rows':pmid_rows}

# ---- R6: ClinicalTrials.gov external validation ----
dp = json.load(open(f'{D}/drug_priority_results.json'))
score = {r['gene']: r['score'] for r in dp['ranking']}
ct_rows = []
for g in GENES:
    try:
        js = get(f'https://clinicaltrials.gov/api/v2/studies?query.term={urllib.parse.quote(g)}&countTotal=true&pageSize=1', timeout=40)
        tot = js.get('totalCount')
    except Exception as e:
        tot = None
    # pregnancy / GDM / diabetes specific
    n_gdm = n_preg = None
    try:
        js2 = get(f'https://clinicaltrials.gov/api/v2/studies?query.term={urllib.parse.quote(g)}&query.cond=gestational%20diabetes&countTotal=true&pageSize=1', timeout=40)
        n_gdm = js2.get('totalCount')
    except Exception: pass
    try:
        js3 = get(f'https://clinicaltrials.gov/api/v2/studies?query.term={urllib.parse.quote(g)}&query.cond=pregnancy&countTotal=true&pageSize=1', timeout=40)
        n_preg = js3.get('totalCount')
    except Exception: pass
    ct_rows.append({'gene':g,'internal_score':score.get(g),'ct_total':tot,'ct_gdm':n_gdm,'ct_pregnancy':n_preg})
    print(f'CT {g:9s} total={tot} gdm={n_gdm} preg={n_preg}', flush=True)
    time.sleep(0.2)

valid = [r for r in ct_rows if r['ct_total'] is not None and r['internal_score'] is not None]
rho, p = spearmanr([r['internal_score'] for r in valid], [r['ct_total'] for r in valid])
r6 = {'数据源':'ClinicalTrials.gov API v2 (2026-12-22快照)',
      '目的':'以完全独立于Open Targets的临床试验注册量检验内部转化排序的外部效度',
      'n_genes':len(valid),'spearman_rho':round(float(rho),4),'spearman_p':round(float(p),4),
      'rows':ct_rows,
      'boundary':('试验注册计数受基因名歧义/搜索词覆盖/适应性试验与观察性研究混杂影响，'
                  '仅作外部效度的粗粒度一致性检验，不是药物开发成功率或因果验证；'
                  '与内部评分共享"该靶点受关注"这一潜在混淆。')}

json.dump({'R5':r5,'R6':r6}, open(f'{D}/R11_ctgov_epmc.json','w'), ensure_ascii=False, indent=1)
print('R5 verified', n_ver, '/', len(refs), 'R6 rho=', round(float(rho),4), 'p=', round(float(p),4), flush=True)
