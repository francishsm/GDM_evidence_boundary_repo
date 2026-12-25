#!/usr/bin/env python3
"""R20: 第二十轮报告 - 全方位检索新数据 + 三向交叉分析."""
import json, os
from docx import Document
from docx.shared import Pt

R = '/workspace/GDM_evidence_boundary_repo/results'
al = json.load(open(f'{R}/R20_tmm_alignment.json'))
cr = json.load(open(f'{R}/results/R20_tmm_gdm_cross.json') if False else open(f'{R}/R20_tmm_gdm_cross.json'))
import glob
n_parts = len(glob.glob('/workspace/GDM_evidence_boundary_repo/scripts/GCST90861010.tsv.gz.parts/*.part'))

doc = Document()
doc.styles['Normal'].font.size = Pt(10.5)

def table(rows):
    t = doc.add_table(rows=len(rows), cols=len(rows[0]))
    t.style = 'Light Grid Accent 1'
    for i, row in enumerate(rows):
        for j, cell in enumerate(row):
            c = t.rows[i].cells[j]
            c.text = str(cell)
            if i == 0:
                for r_ in c.paragraphs[0].runs:
                    r_.bold = True

def para(text, bold=False):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.bold = bold

doc.add_heading('第二十轮：全方位检索新数据与三向交叉分析', level=0)
para('日期：2026-12-23。性质：罕见新数据源检索（先核实创新性后采纳）+ 真实跑数 + 漏洞台账更新。本轮不改动主稿。')

doc.add_heading('检索结果与创新性核实', level=1)
table([
    ['检索角度', '发现', '创新性核实', '裁决'],
    ['孕期纵向蛋白组学 GWAS', 'S-PRESTO n=243 apolipoprotein GWAS 等小样本描述性研究，无全量 pQTL 统计公开', '样本量不足且无公开统计', '不采纳'],
    ['单细胞 eQTL（jaxQTL/JOBS/OneK1K）', '21.5 GB / 6.5 GB 全量 sc-eQTL 均为外周血免疫细胞', '对胎盘机制（R1/R4）无帮助；免疫细胞维度与主线弱相关', '不采纳（组织维度不符）'],
    ['欧洲 POPs 胎盘转录组', 'GitHub 仅有分析脚本，无 eQTL 汇总统计', '无数据', '不采纳'],
    ['Tohoku Medical Megabank 日本女性 GDM GWAS（Kawahara 2025, J Hum Genet, PMID 40119124）', '20,399 日本孕妇 TMM BirThree 队列，3 个 GWS + 26 个 suggestive 位点（Supplementary Table 6）；全量统计声明上传 J-Morp 但尚未公开（SPA 探测无 sumstats 端点）', '文献检索确认无任何 Gu2025×TMM 交叉研究（TMM 论文 2025-03 发表，过新）', '采纳：与 Gu2025 不同团队、不同队列（中国 NIPT vs 日本 TMM）、零样本重叠——真正的独立东亚交叉'],
])

doc.add_heading('真实跑数：三向位点交叉', level=1)
para('方法：① 方向 A——TMM 全部 29 个 GWS/suggestive 位点 rsID 在 Gu2025 发现队列全量汇总统计（GCST90566419，79,869 人，248 MB 缓存）中精确匹配；等位对齐采用 Ensembl variation 正链等位映射（处理 strand-ambiguous 变异：A/T、C/G 标记并在位点级判定中排除）；② 方向 B——11 个 Gu2025 lead 是否出现在 TMM 位点表；③ 第三维——TMM GWS SNP 在 FinnGen 妊娠特异组分全量文件（R18 已校验）中的精确查询。', bold=False)
table([
    ['维度', '结果', '数值'],
    ['A. TMM 位点在中国队列的方向一致性', '13/14 位点方向一致；SNP 级符号一致 16/16；Spearman ρ=0.819（P=1.1e-4）——方向保守但效应量大幅衰减（MDFIC2 logOR≈0.44 vs 中国 beta≈0.055，约 8 倍；chr4 簇约 60 倍）', '13/14；16/16；ρ=0.819'],
    ['A-例外', 'VWDE rs189204633 为 strand-ambiguous 罕见变异（AF 0.01-0.03），方向不可判定（中国 P=0.21 功效不足）', '1/14 不可判定'],
    ['B. Gu2025 lead 在 TMM 位点表', '0/29——11 个 lead 均未出现在 TMM 3 GWS + 26 suggestive 位点中（±500 kb 粗窗口亦为零）；TMM n=20,399 功效有限 + Japonica 芯片覆盖限制，「零出现」不等于排除复制', '0/29'],
    ['C. TMM GWS 在 FinnGen 妊娠特异组分', '15 个 SNP 精确查询全部名义不显著（最强 rs4564939 P=0.016；MDFIC2 P=0.07-0.52）——日本 GWS 位点不是妊娠特异组分信号', '0 GWS / 15'],
])
para('关键严谨性说明：Gu2025 汇总统计的 effect_allele_frequency 列在同一位点（MDFIC2）内部自相矛盾（rs7643571 EA=A AF=0.873 而 rs35432242 EA=A AF=0.134），故 AF 不能用于对齐；本分析以 Ensembl 正链等位字符为唯一权威对齐依据，并在报告中如实记录该数据质量限制。', bold=True)

doc.add_heading('对主线与漏洞台账的影响', level=1)
para('① R2（独立东亚复制）更新：由「无独立东亚复制」细化为「双向位点交叉已完成——日本与中国 GDM 位点几乎不共享（0/29 与 0/11 双向），但日本位点的方向在中国普遍保守（16/16 SNP 一致）而效应量衰减 8-60 倍」。这是东亚内部异质性的真实外部数据点，把「东亚」从同质群体中解耦，与主稿边界表述兼容且无需改动主稿。')
para('② 新增边界（第四条候选）：日本 GDM GWS 位点（MDFIC2/BACH2/VWDE 等）与 FinnGen 妊娠特异组分零重叠，支持日本位点更可能由基因×环境（TMM 论文主题即营养/心理交互）或人群特异因素驱动，而非妊娠特异遗传架构——如实作为假设生成表述。')
para('③ 方法边界（新增）：Gu2025 汇总统计 AF 列存在内部不一致（同一文件内同位点两个 SNP 的同义 EA 频率一高一低），任何依赖该 AF 列的对齐/推断都不可靠——已在本轮及后续分析中规避。')

doc.add_heading('N2 跨祖先验证进展', level=1)
para(f'GCST90861010（906 MB 多祖先 GDM meta）断点下载继续推进：当前 {n_parts}/433 块（{n_parts*2} MB）。REST API 官方弃用、FTP 协议不可用、HTTPS 单连接 0.06 MB/s。验证脚本就绪，完整后运行 R19_ancestry_verify.py 即补齐 SAS/AFR/HIS lead 级验证。')

doc.add_heading('漏洞台账（本轮后）', level=1)
table([
    ['编号', '状态'],
    ['R2 独立东亚复制', '显著更新：双向交叉完成（方向一致 + 效应衰减 + 位点不共享）；正向 lead 级复制仍不可得（TMM 全量统计未公开），维持「无独立东亚 lead 级复制」核心表述'],
    ['R1/R4 胎盘机制', '维持边界（假设生成）'],
    ['R3 基因指派歧义', '维持（Hi-C+PWAS 部分缓解）'],
    ['R6 转化排序', '维持（仅说明性）'],
    ['N2 跨祖先验证', '进行中（33+/433 块）'],
    ['N3 细胞分辨率', '维持（sc-eQTL 数据均为免疫细胞，胎盘 sc-eQTL 不存在）'],
    ['R7 仓库 DOI', '移交作者'],
    ['新增：Gu2025 AF 列内部不一致', '已规避（以等位字符对齐为准）'],
    ['新增：日本位点人群特异边界', '假设生成表述'],
])

doc.add_heading('产出与可复现性', level=1)
para('结果文件：R20_tmm_gdm_cross.json（双向原始交叉）、R20_tmm_alignment.json（正链对齐 + 三向汇总 + key_findings）。')
para('脚本：R20_tmm_cross.py、R20c_alignment.py、R20_draw.py。')
para('图件：思路BC（三向交叉图）。')

out = '/workspace/第二十轮_全方位检索与三向交叉报告.docx'
doc.save(out)
print('saved', out)
