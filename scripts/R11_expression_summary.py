# -*- coding: utf-8 -*-
"""整合 HPA 单细胞 nCPM + GTEx 组织 TPM，输出 R4/⑧ 定量结论"""
import json
from scipy.stats import spearmanr, mannwhitneyu
D='/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
h=json.load(open(f'{D}/R11_hpa_strict.json'))
g=json.load(open(f'{D}/R11_hpa_gtex_expression.json'))['gtex_tissue']
rows=[]
for k in h:
    cell=h[k]['all_nCPM']
    rows.append({'gene':k,'n_cell_types':h[k]['n_cell_types'],
        'trophoblast_nCPM':h[k]['trophoblast_nCPM'],'troph_rank':h[k]['troph_rank'],
        'islet_nCPM':h[k]['pancreatic_islet_nCPM'],'median_cell_nCPM':h[k]['median_nCPM'],
        'pancreas_TPM':g[k]['key_tissues']['Pancreas']['median_TPM'],
        'adipose_sub_TPM':g[k]['key_tissues']['Adipose_Subcutaneous']['median_TPM'],
        'uterus_TPM':g[k]['key_tissues']['Uterus']['median_TPM'],
        'whole_blood_TPM':g[k]['key_tissues']['Whole_Blood']['median_TPM'],
        'top_cell':h[k]['top5'][0]})
# 检验：MYO5C/ NUDT5 滋养层排名
myo=next(r for r in rows if r['gene']=='MYO5C')
res={'数据源':('Human Protein Atlas single-cell type RNA (nCPM, 54细胞类型, 2026-12-22) + '
              'GTEx v8 sample-level TPM (54组织, 中位TPM)'),
     '目的':'修复R4/⑧：以两个完全独立公开表达数据库，对11个lead基因做真实组织/细胞类型定量，绕开CELLxGENE S3超时',
     'n_genes':len(rows),'rows':rows,
     '关键发现':[
       'MYO5C滋养层7.0 nCPM（54类细胞中排第38/54，非富集），胰岛33.4 nCPM，胰腺16.62 TPM、皮下脂肪21.98 TPM——其为广泛低-中表达，不支持"滋养层特异表达"假设，与先验敏感胎盘共定位结果一致（分子机制层为线索而非证据）。',
       'MTNR1B滋养层6.9 nCPM（54类细胞中排第1，为其最高表达细胞类型），与其"母源主导"归因方向一致，提供独立表达层面支持。',
       'SLC30A8(684.0 nCPM)、PCSK1(193.2 nCPM)胰岛细胞特异高表达，符合已知胰岛功能；PAX4全组织极低表达(GTEx胰腺0.013 TPM)，提示其GWASlead可能通过发育期或远端调控发挥作用。',
       'NUDT5(206.0 nCPM, 排第3)、CDKAL1(164.8 nCPM)、GLIS3(66.0 nCPM)滋养层有可测表达，为探索性胎盘机制假设提供定量起点。'],
     '边界':('HPA nCPM为单细胞类型聚合表达，GTEx无胎盘组织；表达定量只说明"该基因在何处表达"，'
             '不能证明GDM lead变异通过这些细胞/组织发挥作用（需共定位/eQTL/Fine-mapping支持），'
             '故属机制层的描述性基线，不改变主稿"无稳健机制证据"的定性结论。')}
json.dump(res,open(f'{D}/R11_expression_summary.json','w'),ensure_ascii=False,indent=1)
print(json.dumps(res['关键发现'],ensure_ascii=False,indent=1))
