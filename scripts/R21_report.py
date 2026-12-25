#!/usr/bin/env python3
"""R21 report: 第二十一轮报告 docx."""
import json
from docx import Document
from docx.shared import Pt, RGBColor, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH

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
    return p

def para(t, bold=False, size=11):
    p = doc.add_paragraph()
    r = p.add_run(t)
    r.bold = bold
    r.font.size = Pt(size)
    return p

def bullet(t):
    p = doc.add_paragraph(style='List Bullet')
    p.add_run(t)
    return p

pw = json.load(open('/workspace/GDM_evidence_boundary_repo/results/R21_placental_weight.json'))
ph = json.load(open('/workspace/GDM_evidence_boundary_repo/results/R21_leads_phewas.json'))
ld = json.load(open('/workspace/GDM_evidence_boundary_repo/results/R21b_ld1000g.json'))

title = doc.add_heading('第二十一轮：罕见新数据源检索（胎盘重量GWAS）、五维正交交叉与主线逻辑增强', level=0)
para('日期：2026-12-23。性质：罕见新数据源检索（先核实创新性后采纳）+ 真实跑数 + 漏洞台账更新 + 主线逻辑严密性增强。本轮对主稿做最小化同步（新增胎盘重量正交分析一句级表述）。', size=10)

h('一、检索结果与创新性核实')
tbl = doc.add_table(rows=1, cols=3)
tbl.style = 'Light Grid Accent 1'
hdr = tbl.rows[0].cells
hdr[0].text = '检索角度'
hdr[1].text = '发现'
hdr[2].text = '裁决'
rows = [
    ('EGG 胎盘重量 GWAS（Beaumont 2023, Nat Genet, PMID 37798380）',
     '母体基因型 n=61,228 / 胎儿基因型 n=65,405 全量汇总统计公开（egg-consortium.org，GRCh37，~1,100 万-1,500 万变异），直接对接主线「母胎分离 × 胎盘机制」',
     '采纳（全新第五独立维度）'),
    ('GWAS Catalog REST v2 PheWAS（11 lead 的已知关联性状谱）',
     'API v2 可用；GLIS3 有 3 项既往 GDM GWAS 记录（Zhao 2026 FE、Pujol Gualdo 2025 Nat Med、Li 2023 Endocr J）、CDKAL1 有 2 项（GenDiP/Brito Nunes 2026 NC、Pervjakova 2022 HMG）；其余 8 lead 无既往 GDM 记录',
     '采纳（外部一致性 + 增量定位）'),
    ('Brito Nunes 2026（GenDiP 正式发表版, PMID 42225636）',
     '为第 11-12 轮已整合的 GenDiP EAS/EUR 数据的正式发表；其 meta 包含已用数据，无新增独立性',
     '不重复采纳（已在主稿）'),
    ('PACE 胎盘 cis-meQTL 汇总统计',
     '胎盘 mQTL 研究仅有已发表位点列表（866/4,342 个），无公开全量统计',
     '不采纳（无数据）'),
    ('先兆子痫 GWAS（Steinthorsdottir 2020 deCODE, GCST90013478）',
     'full_summary_stats_available=false；且 FinnGen R13 妊娠端点（含 O15_PREECLAMPS）已在第 15 轮 lead 级查询',
     '不重复采纳（已覆盖）'),
]
for a, b, c in rows:
    r = tbl.add_row().cells
    r[0].text = a; r[1].text = b; r[2].text = c

h('二、真实跑数（三块新分析）')
h('2.1 Gu2025 lead × EGG 胎盘重量 GWAS 全量交叉（第五独立维度）', 2)
para('方法：两份全量文件流式扫描（母体 14,930,692 行、胎儿 13,311,132 行），提取 11 个 Gu2025 lead 的精确 rsID 行与 ±500 kb 窗口内最小 P SNP（窗口级经染色体核对修正，EUR-LD proxy 仅作敏感性）；等位对齐以 EGG 显式 Allele1/Allele2 对 Gu2025 发现效应等位基因定符号。')
para('关键结果：', bold=True)
bullet('Bonferroni 显著（20 检验，α=0.0025）：GLIS3 rs10758593 母体效应 P=0.00213（β=+0.0176，与 GDM 方向一致）；CDKAL1 rs9348441 胎儿效应 P=9.44×10⁻⁵（对齐后 β=+0.0237，与 GDM 方向一致——与「胎儿胰岛素介导胎盘生长」的独立文献叙事兼容）。')
bullet('母体途径跨表型一致性：10 个可评估 lead 中 8 个方向一致（binomial 双侧 P=0.109），Spearman ρ=0.673（P=0.033）——GDM 母体血糖效应越大的等位基因，其母体基因型下的胎盘重量效应越大。这是「GDM lead 主要通过母体基因组作用」主线的第五个独立数据源支持，且为连续量化（非计数）证据。')
bullet('胎儿途径无一致性：4/10 方向一致（P=0.754），ρ=−0.347（P=0.33）。母胎途径的分离在独立外部数据中得到重现。')
bullet('妊娠特异位点：MTNR1B rs10466351 母体 P=0.019（名义、方向一致，未过 Bonferroni）；PCSK1 rs2882298 母体 P=0.59/胎儿 P=0.082 均无证据；PAX4 rs2233580 为罕见变异在 EGG 文件中缺失。')
bullet('窗口级敏感性：PCSK1 胎儿窗口最优 rs3822683（chr5:96,080,883，lead 下游 ~311 kb）P=9.68×10⁻⁸；经 1000G phase3 EUR 基因型直接计算（503 人），与 lead rs2882298 的 EUR r²=0.001——为同区域独立信号，不构成 lead 的胎盘 proxy（如实作为假设生成表述）。PAX4 母体窗口 rs182559040（AF=0.0036）P=1.5×10⁻⁶。')

h('2.2 GWAS Catalog v2 PheWAS（lead 多效性谱）', 2)
bullet('既往 GDM 文献外部一致性：GLIS3、CDKAL1 在 2022-2026 年多项独立 GDM GWAS 中重复报告；MTNR1B 的 GDM 条目来自 Gu2025 自身收录。其余 8 个 lead（含 PAX4、PCSK1、SLC30A8、KCNJ11、DGKB、FOXA2、NUDT5、MYO5C）无任何既往 GDM GWAS 记录——正面定位 Gu2025 的发现增量。')
bullet('胎盘/妊娠并发症性状桶：11 个 lead 的 GWAS Catalog 全部关联记录中，出生结局/胎盘/妊娠并发症相关性状均为零——与第 17 轮三源一致负结果、本轮 EGG 胎盘重量 lead 级零证据（妊娠特异位点）互相印证。')

h('2.3 数据与方法边界（新增）', 2)
bullet('EGG 胎盘重量为欧洲人群——跨祖先外推受限，全部结论按描述性/假设生成表述。')
bullet('CDKAL1、KCNJ11、DGKB 为 strand-ambiguous 变异，但 EGG 文件提供显式 Allele1/Allele2，符号对齐不受正链歧义影响（与第 20 轮 Gu2025 AF 列不可用的情形不同）。')
bullet('窗口级最小 P SNP 不等于 lead 的 LD proxy（本轮 PCSK1 即为反例 r²=0.001）——凡未经 LD 核实的窗口信号一律标注为区域级观察。')

h('三、对主线与漏洞台账的影响')
bullet('R1/R4（胎盘机制边界）重大更新：由「三源一致负结果的反向校准」升级为「五维正交框架」——胎盘 eQTL（东亚）、PACE 甲基化（校正/未校正）、FinnGen 妊娠端点、GWAS Catalog 性状谱、EGG 胎盘重量（母体+胎儿）五个独立维度。妊娠特异位点在全部五维中均无机制级证据（MTNR1B 胎盘重量仅名义）；同时获得正向量化维度：母体途径 ρ=0.673（P=0.033）+ GLIS3/CDKAL1 两个 Bonferroni 显著跨表型点。主稿最小同步一句级表述。')
bullet('主线逻辑严密性增强：「母胎分离」从发现队列内部的 BETA_M/BETA_F 分解，扩展到独立外部 EGG 母体/胎儿基因型分解 GWAS——两条途径的分离在第二个独立数据集中重现（母体一致、胎儿不一致），且方向与 Gu2025 相同。这是本轮对主线最重要的加固。')
bullet('R6（转化排序）：PheWAS 多效性谱为转化评分提供外部注释背景（8/11 位点为文献新发现，支持「新位点优先转化研究」排序的合理性）；维持说明性定位。')
bullet('R2：GenDiP 正式发表版（Brito Nunes 2026 NC）确认第 11-12 轮整合的 EAS/EUR 数据与正式发表一致，主稿无需改动；TMM 日本全量统计仍未公开。')

h('四、N2 跨祖先验证进展')
para('GCST90861010（906 MB 多祖先 GDM meta）断点下载继续：当前 63/433 块（~126 MB，约 15%）。EBI 限速 ~0.07-0.1 MB/s。R19_ancestry_verify.py 已就绪，完整后运行即补齐 SAS/AFR/HIS lead 级验证。')

h('五、漏洞台账（本轮后）')
tbl2 = doc.add_table(rows=1, cols=2)
tbl2.style = 'Light Grid Accent 1'
hdr = tbl2.rows[0].cells
hdr[0].text = '编号'
hdr[1].text = '状态'
for a, b in [
    ('R1/R4 胎盘机制', '重大更新：五维正交框架完成——妊娠特异位点五维均无机制证据（边界校准），母体途径获正向量化支持（ρ=0.673, P=0.033；GLIS3/CDKAL1 Bonferroni 显著跨表型点）'),
    ('R2 独立东亚复制', '维持：GenDiP EAS/EUR lead 级复制已在主稿（正式发表版确认）；TMM 日本全量统计未公开，双向位点交叉已完成（第 20 轮）'),
    ('R3 基因指派歧义', '维持（Hi-C+PWAS 部分缓解）'),
    ('R6 转化排序', '部分增强：PheWAS 多效性谱作为外部注释背景；维持说明性'),
    ('N2 跨祖先验证', '进行中（63/433 块）'),
    ('N3 细胞分辨率', '维持（胎盘 sc-eQTL 不存在；GO 单细胞矩阵表达定量已在第 11 轮补齐）'),
    ('R7 仓库 DOI', '移交作者'),
    ('新增：EGG 窗口信号≠LD proxy', '已规避：PCSK1 rs3822683 经 1000G EUR 直接计算 r²=0.001，标注为区域级独立信号'),
    ('新增：跨祖先外推限制', 'EGG 胎盘重量为欧洲人群——全部结论降级为描述性/假设生成'),
]:
    r = tbl2.add_row().cells
    r[0].text = a; r[1].text = b

h('六、产出与可复现性')
bullet('结果文件：R21_placental_weight.json（全量扫描交叉+综合统计）、R21_leads_phewas.json（v2 PheWAS）、R21b_ld1000g.json（1000G EUR r²）。')
bullet('脚本：R21_placental_weight.py、R21_phewas.py、R21b_ld1000g.py、R21_draw.py、R21_report.py。')
bullet('图件：思路BD（GDM lead × 胎盘重量 GWAS 正交交叉双面板）。')
bullet('数据源：egg-consortium.org/PW/（CC-BY，引用 Beaumont 2023 PMID 37798380）；GWAS Catalog REST v2；1000G phase3 v5b GRCh37。')

doc.save('/workspace/第二十一轮_罕见新数据源_胎盘重量GWAS五维正交与主线逻辑增强报告.docx')
print('saved report')
