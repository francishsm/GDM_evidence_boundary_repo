#!/usr/bin/env python3
"""R22 report: 第二十二轮报告 docx."""
import json
from docx import Document
from docx.shared import Pt, RGBColor, Cm

doc = Document()
style = doc.styles['Normal']
style.font.name = 'Times New Roman'
style.font.size = Pt(11)
for s in doc.sections:
    s.top_margin = Cm(2.2); s.bottom_margin = Cm(2.2)

def h(t, lvl=1):
    p = doc.add_heading(t, level=lvl)
    for r in p.runs:
        r.font.color.rgb = RGBColor(0x1F, 0x3B, 0x5C)

def para(t, bold=False, size=11):
    p = doc.add_paragraph()
    r = p.add_run(t); r.bold = bold; r.font.size = Pt(size)
    return p

def bullet(t):
    doc.add_paragraph(style='List Bullet').add_run(t)

col = json.load(open('/workspace/GDM_evidence_boundary_repo/results/R22_placental_coloc.json'))

doc.add_heading('第二十二轮：位点级coloc共定位（lead级一致性提升至因果变异级）与转化叙事交叉', level=0)
para('日期：2026-12-23。性质：按第二十一轮建议推进 ② 位点级（credible-set 级）共定位与 ③ GLIS3/CDKAL1 跨表型点×药物靶点证据交叉；真实跑数 + 漏洞台账更新 + 主稿最小同步。', size=10)

h('一、位点级 coloc.abf 共定位（新跑数）')
para('方法：Gu2025 GDM 全量汇总统计（GCST90566419，n=79,869，12,024 病例）经 pyliftover（hg38ToHg19）由 GRCh38 转至 GRCh37——诊断确认 Gu2025 全量为 GRCh38（rs2882298 偏移 664 kb，与第 18 轮发现一致），并显式记录 GLIS3 区域因 chr9 短臂坐标稳定而无需转换导致的假交集教训。与 EGG 胎盘重量（母体 n=61,228 / 胎儿 n=65,405）按位置交集（±500 kb，1,700-3,057 SNP/区域，MHC 风格等位双校验对齐，MAF 1-99% 过滤）；两数据源样本不重叠（中国 vs 欧洲）满足 coloc 前提；coloc.abf 主口径 p12=1×10⁻⁵（主稿约定）+ p12=1×10⁻⁶ 敏感性。')
para('关键结果：', bold=True)
bullet('CDKAL1 × 胎儿基因型：H4=0.831（p12=1e-5）——全表最高；p12=1e-6 时降至 0.330，先验敏感，如实降级为「中等-高且先验敏感」。与 lead 级 Bonferroni 显著（P=9.44×10⁻⁵，第 21 轮）+ 方向一致相互印证：CDKAL1 为「胎儿胰岛素介导胎盘生长」通路的独立队列最强候选，与 2026 年发表的 FPG→胎盘重量→先兆子痫两步 MR 文献叙事兼容。')
bullet('GLIS3 × 母体：H4=0.228（敏感性 0.029）；MTNR1B × 母体：H4=0.156（敏感性 0.018）——中等证据、先验敏感。')
bullet('妊娠特异位点：PCSK1 母体 H4=0.005 / 胎儿 0.000；PAX4 均 0.001——妊娠特异位点在因果变异级同样无胎盘重量共享信号，与五维正交框架一致。')
bullet('其余 17 组（11 lead × 2 模型）H4≤0.037——GDM lead 区域与胎盘重量的共享因果变异总体稀缺，主导模式为 H3（两个不同因果变异）。')

h('二、GLIS3/CDKAL1 × 药物靶点证据交叉')
bullet('CDKAL1：tier A 成药性（2 个 modality 证据）+ PheWAS 含「降糖药使用」既往关联（GWAS Catalog）+ T2D 并发症谱（肾病/视网膜病/神经病）+ 本轮胎儿胎盘重量 coloc H4=0.831 → 妊娠维度转化叙事最强的候选，建议作为「胎儿途径优先研究靶点」表述（假设生成）。')
bullet('GLIS3：tier B（无 modality 证据）+ 全糖谱既往关联（T1D/T2D/GDM/HbA1c/OGTT）+ 本轮母体胎盘重量 coloc H4=0.228 → 维持 tier B，定位为母体胎盘机制候选而非转化靶点。')
bullet('叙事一致性检查：跨表型显著点（第 21 轮）与 coloc 结果完全同向——lead 级显著的两个位点正是 coloc H4 最高的两个位点，无矛盾组合。')

h('三、方法边界（新增）')
bullet('coloc 先验敏感性：CDKAL1 胎儿 H4 由 0.831（p12=1e-5）降至 0.330（p12=1e-6）——所有 coloc 表述必须同时报告两口径（主稿已同步）。')
bullet('跨数据集 MAF 质量依赖：Gu2025 AF 列已知存在局部内部矛盾（第 20 轮）；11 lead 区域 AF 经 1-99% 过滤，coloc 结果按描述性表述。')
bullet(' ancestry 差异：GDM（中国）与胎盘重量（欧洲）LD 结构不同，共享因果变异推断跨祖先降级。')

h('四、N2 跨祖先验证进展')
para('GCST90861010 断点下载 83/433 块（167 MB，约 19%），下载进程稳定推进（EBI 限速 ~0.07-0.1 MB/s）。R19_ancestry_verify.py 就绪。')

h('五、漏洞台账（本轮后）')
tbl = doc.add_table(rows=1, cols=2)
tbl.style = 'Light Grid Accent 1'
tbl.rows[0].cells[0].text = '编号'; tbl.rows[0].cells[1].text = '状态'
for a, b in [
    ('R1/R4 胎盘机制', '再更新：lead 级（第 21 轮）→ 因果变异级（本轮 coloc）。CDKAL1 胎儿 H4=0.831 为首个机制级共享信号（先验敏感）；妊娠特异位点 PCSK1/PAX4 因果级零证据；MTNR1B 母体 0.156 中等'),
    ('R2 独立东亚复制', '维持（GenDiP 已在稿；TMM 未公开）'),
    ('R3 基因指派歧义', '部分缓解新增：CDKAL1 coloc 支持 CDKAL1 本身（而非邻近基因）为胎儿胎盘重量效应候选基因'),
    ('R6 转化排序', '增强：CDKAL1 妊娠维度叙事（tier A + 降糖药 PheWAS + coloc）；GLIS3 维持 tier B'),
    ('N2 跨祖先验证', '进行中（83/433 块）'),
    ('N3 细胞分辨率', '维持'),
    ('R7 仓库 DOI', '移交作者'),
]:
    r = tbl.add_row().cells
    r[0].text = a; r[1].text = b

h('六、主稿最小同步')
para('第 3.16 节新增段扩展两句：coloc.abf 结果（CDKAL1 胎儿 H4=0.831/0.330 先验敏感；GLIS3 母体 0.228；MTNR1B 母体 0.156；PCSK1/PAX4 ≤0.005）+ 降级表述（prior-sensitive and hypothesis-generating）。Data availability 已在第 21 轮更新。')

h('七、产出与可复现性')
bullet('结果：R22_placental_coloc.json（22 组 coloc 后验）。')
bullet('脚本：R22_extract_regions.py（liftOver+位置交集+等位对齐）、R22_coloc.py（R coloc.abf 调度）、R22_draw.py、R22_report.py。')
bullet('图件：思路BE（coloc H4 条形图，主口径+敏感性双标注）。')
bullet('过程文件：/tmp/r22（per-lead TSV 与 R 脚本），大文件缓存 /tmp/r21（EGG 1.1 GB）与 expansion/（Gu 全量 248 MB）保留用于复现。')

doc.save('/workspace/第二十二轮_位点级coloc共定位与转化叙事交叉报告.docx')
print('saved')
