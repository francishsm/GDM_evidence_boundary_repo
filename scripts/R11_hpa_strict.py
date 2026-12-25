# -*- coding: utf-8 -*-
"""严格解析 HPA single-cell 页面中带 nCPM 标注的 54 类细胞表达（排除其他图表数值）。"""
import json, re, time, urllib.request, statistics

D = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
prev = json.load(open(f'{D}/R11_hpa_gtex_expression.json'))
ens = prev['ensembl_ids']

def get(url, timeout=45, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent':'Mozilla/5.0'})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode('utf-8','ignore')
        except Exception:
            if k==tries-1: raise
            time.sleep(1.0*(k+1))

strict = {}
for g, eid in ens.items():
    html = get(f'https://www.proteinatlas.org/{eid}/single+cell', timeout=50)
    # 只取 tooltip 内含 nCPM 的条目
    entries = re.findall(r'"label":"([^"]+)","legend":"([^"]+)","value":"([0-9.]+)","color":"[^"]+","category":"[^"]+","tooltip":"[^"]*?([0-9.]+) nCPM', html)
    cell = {lab: float(val) for lab, leg, val, ncpm in entries}
    # 若无匹配，退回到 54 类图（含 nCPM tooltip 的块）
    if not cell:
        block = re.findall(r'"label":"([^"]+)","legend":"([^"]+)","value":"([0-9.]+)","color":"[^"]+","category":"[^"]+","tooltip":"<b>[^<]*</b><br><b>[^<]*</b><br><b>([0-9.]+) nCPM', html)
        cell = {lab: float(val) for lab, leg, val, ncpm in block}
    troph = cell.get('Trophoblast cells')
    islet = cell.get('Pancreatic islet cells')
    others = [v for k,v in cell.items() if k not in ('Trophoblast cells','Pancreatic islet cells')]
    med = statistics.median(cell.values()) if cell else None
    rank_troph = (sum(1 for v in cell.values() if v > troph)+1) if troph is not None else None
    strict[g] = {'n_cell_types':len(cell),'trophoblast_nCPM':troph,'pancreatic_islet_nCPM':islet,
                 'median_nCPM':med,'troph_rank':rank_troph,
                 'top5':sorted(cell.items(),key=lambda x:-x[1])[:5],'all_nCPM':cell}
    print(f'{g:9s} n={len(cell):3d} troph={troph} (rank {rank_troph}) islet={islet} med={med} top1={strict[g]["top5"][0]}',flush=True)
    time.sleep(0.25)

json.dump(strict, open(f'{D}/R11_hpa_strict.json','w'), ensure_ascii=False, indent=1)
print('DONE',flush=True)
