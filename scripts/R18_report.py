# -*- coding: utf-8 -*-
"""R18 report: data-channel breakthrough + component nominal verification."""
import json, os
from docx import Document
from docx.shared import Pt, RGBColor, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH

REPO = '/workspace/GDM_evidence_boundary_repo'
nom = json.load(open(os.path.join(REPO, 'results/R18_component_nominal_verify.json')))
cls = json.load(open(os.path.join(REPO, 'results/R18_classification_fixed.json')))

doc = Document()
st = doc.styles['Normal']
st.font.name = 'Calibri'
st.font.size = Pt(10.5)

def h(text, lvl=1):
    p = doc.add_heading(text, level=lvl)
    return p

def para(text, bold=False, size=None):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.bold = bold
    if size: r.font.size = Pt(size)
    return p

def bullet(text):
    p = doc.add_paragraph(style='List Bullet')
    p.add_run(text)

def table(headers, rows, widths=None):
    t = doc.add_table(rows=1 + len(rows), cols=len(headers))
    t.style = 'Light Grid Accent 1'
    for i, htxt in enumerate(headers):
        c = t.rows[0].cells[i]
        c.text = htxt
        for r_ in c.paragraphs[0].runs: r_.bold = True
    for ri, row in enumerate(rows):
        for ci, v in enumerate(row):
            t.rows[ri + 1].cells[ci].text = str(v)
    return t

h('第十八轮 创新性核实与数据渠道突破——GWAS-by-subtraction 全量组分汇总统计完整下载与组分定点校验（VE/N5 修复）', 0)
para('日期：2026-12-22。性质：数据获取渠道突破 + 既有结论的真实数据校验 + 漏洞台账更新。本轮不改动主稿。', size=9)

h('一、本轮任务与渠道排查结果', 1)
para('任务：为第十六轮遗留的 VE/N5 项（Zenodo Non_T2D_GDM.txt.gz 309 MB 组分全量统计）寻找 Zenodo 限流之外的替代下载渠道。逐项排查结果如下（全部真实探测）：')
table(['渠道', '探测方式', '结果'],
      [['GWAS Catalog', 'v1 REST API（410 Gone）+ v2 API 按 PMID 42174728 查询', '未收录该研究，无汇总统计镜像'],
       ['论文数据可用性声明', '抓取 Genome Medicine 全文（BMC）', '唯一官方源 = Zenodo 19532939（CC BY 4.0），共 4 个文件'],
       ['Zenodo 版本历史', 'records/19532939/versions API', '仅 1 个版本，无旧版可绕行'],
       ['作者 GitHub（Arthur1021，华西 Zhou Siquan）', 'GitHub API 全仓库枚举（9 个）', '均为 PWAS/MWAS/预测模型脚本仓库，无数据镜像'],
       ['OSF / figshare', 'API 检索', '无该数据集'],
       ['出版商补充文件', 'BMC static-content（第 16 轮已取得 MOESM1，含 39 张表）', '已有；全量汇总统计只在校 Zenodo'],
       ['Zenodo 本体', '8 并发 × 4 MB 分块断点续传（R17_par_dl.py）', '限流缓解后成功：74/74 块、308,815,948 字节、md5 42f299f7375f89c52b42e19a28757a9c、0 失败']])
para('结论：Zenodo 是唯一渠道；本不强求的完整下载在本轮真实完成，VE/N5 从「暂缓」升级为「已解决」。', bold=True)

h('二、文件格式与目标变集', 1)
para('Non_T2D_GDM.txt.gz = 发现期（FinnGen 输入）GDM 的 T2D 非依赖组分全量统计，GRCh37，10 列（SNP/CHR/BP/MAF/A1/A2/est/SE/Z_Estimate/Pval_Estimate）。目标变集 331 个：11 个 Gu2025 东亚 lead + Table S1 复制期非依赖组分 GWS 独立 SNP（44）+ Table S5 T2D 依赖组分 lead（281）。精确 rsID 全文流式匹配：命中 329/331（未命中：rs2233580 [PAX4 lead，FinnGen 文件缺失] 及 1 个 S5 变异）。')

h('三、11 个 lead 的组分名义校验（真实跑数结果）', 1)
rows = []
for r in cls['leads']:
    g = r['gene']
    n = r['nominal_discovery_nonT2D']
    nm = n['p'] if n else None
    dep = r['nearest_dependent_lead']; ind = r['nearest_independent_lead']
    rows.append([g, r['rsid'],
                 f"{n['beta']:.3f}" if n else '—',
                 f"{nm:.3g}" if nm else '—',
                 f"{ind['rs']}({ind['d']/1000:.1f} kb)" if ind else '—',
                 f"{dep['rs']}({dep['d']/1000:.1f} kb)" if dep else '—',
                 r['classification_fixed'].replace(' (pregnancy-specific) component locus', '').replace(' component locus', '')])
table(['基因', 'lead rsID', 'β(非依赖组分)', '名义 P(非依赖组分)', '最近非依赖组分 lead(S3/S4)', '最近依赖组分 lead(S5)', '修正后分类'], rows)

h('四、两项关键发现', 1)
h('发现 1：PCSK1 是第二个妊娠特异（T2D 非依赖）组分位点', 2)
bullet('PCSK1 lead rs2882298（PCSK1 3\'UTR；GRCh37 5:95,727,175 位于 PCSK1 5:95,726,119–95,769,847 内；GRCh38 5:96,391,471 位于 PCSK1 5:96,390,333–96,434,248 内，双构建经 grch37.rest.ensembl.org 与 NCBI RefSeq 双重核实）在发现期非依赖组分中 β=0.324、Z=10.53、P=6.53e-26——达到全基因组显著。')
bullet('同位点的发现期非依赖组分 lead 已在论文 Table S3/S4 中：rs13167145（距 15.0 kb）与 rs9285019（距 7.9 kb）。')
bullet('与第十六轮 PWAS 支撑（Z=−10.5，唯一妊娠特异组分蛋白级证据）形成「遗传 GWS + 蛋白组」双重证据链；亦与 Gu2025 原文将 PCSK1 归为 GDM-predominant（非 T2D 共享）一致。')
bullet('MTNR1B rs10466351 发现期 P=1.68e-85、复制期 S1 P=8.82e-78，两阶段一致——妊娠特异组分结论加倍稳固（2 个位点）。')
h('发现 2：修正第十六轮分类中的一个构建版 bug', 2)
para('第十六轮邻近性分类把 GRCh38 的 lead 坐标直接与 GRCh37 的 MOESM1 表格比对。chr5 5q13 区域两构建版真实偏移约 664 kb（经 UCSC hg38ToHg19 链与 grch37.rest 权威坐标确认），导致 3 个位点被误判为「不属任一组分」：')
table(['基因', '第十六轮（bug）', '本轮修正', '依据'],
      [['PCSK1', '不属任一组分（6.1 Mb）', 'T2D 非依赖（妊娠特异）组分', 'S3/S4 同位点 lead 7.9–15.0 kb + 名义 GWS P=6.5e-26'],
       ['SLC30A8', '不属任一组分（1.0 Mb）', 'T2D 依赖组分', 'S5 lead rs11558471 距 5.7 kb'],
       ['MYO5C', '不属任一组分（237 kb）', 'T2D 依赖组分', 'S5 lead rs79400013 距 54.7 kb']])
para('修正后 11 个 lead：妊娠特异组分 2（MTNR1B、PCSK1）、T2D 依赖 7（GLIS3、SLC30A8、KCNJ11、DGKB、CDKAL1、NUDT5、MYO5C）、不属任一组分 2（PAX4、FOXA2）。MTNR1B 位点内同时存在 rs10830963（T2D 依赖组分 lead，距 10.7 kb）——同一基因两位点分属两组分，与 Cholesky 模型设计自洽。生物学方向全部与既有知识（SLC30A8/KCNJ11/GLIS3 为经典 T2D 基因）吻合。')

h('五、诚实性边界', 1)
bullet('发现期组分统计基于 FinnGen（欧洲 ancestry）；校验的是「组分分类逻辑」，不是东亚复制。')
bullet('Table S1（复制期）与发现期文件的 -log10P 近对角相关（42 个共享变异）反映两阶段 GDM GWAS 均含 FinnGen 样本的重叠，而非文件混用；高显著端复制期 P 系统性弱于发现期，方向正确。')
bullet('邻近性（≤100 kb）分类为描述性，不推断因果或 LD；PAX4 lead rs2233580 在 FinnGen 组分文件中缺失，其「不属任一组分」仅由邻近性支持。')
bullet('主稿三条边界不变；主稿本轮零改动。')

h('六、漏洞台账更新', 1)
table(['编号', '内容', '状态'],
      [['N5/VE', '组分全量统计不可达，lead 级 nominal 验证缺失', '已解决：完整下载 + 329/331 精确校验 + 分类修正'],
       ['R3', '组分/机制基因指派', '进一步增强（PCSK1 遗传+蛋白双证据）'],
       ['R1/R4', '胎盘机制证据薄弱', '维持（第 14/17 轮已如实校准）'],
       ['R2/R7/N2/N3/N4', '独立东亚复制等', '维持既有表述'],
       ['新增', '第十六轮分类构建版 bug', '本轮发现并修正（含 R16 结果文件补丁说明）']])

h('七、下一步思路与可行性/创新性评估', 1)
table(['思路', '可行性', '创新性', '裁决'],
      [['S1：把 PCSK1 双证据（遗传 GWS P=6.5e-26 + PWAS Z=−10.5）写入 response/讨论，将「妊娠特异组分」表述从 MTNR1B 唯一更新为 MTNR1B+PCSK1 两位点', '高（全部数据已在手，一句话改动）', '中（整合性增量，无新方法）', '采纳：投稿材料更新时使用'],
       ['S2：以修正后两位点重测「妊娠特异组分 vs 母胎效应」外部效度相关（第 14 轮 ρ=−0.042 仅含 MTNR1B）', '中（需重跑 R14 管线，n=2 位点统计功效极低）', '低（n 太小，结论不稳）', '不采纳：如实记录 n=2 无法支撑相关推断'],
       ['S3：下载 T2D_GDM.txt（867 MB）对 7 个 T2D 依赖位点做对称名义校验', '高（渠道已打通，脚本可复用）', '低（S5 表已覆盖依赖组分 lead）', '可选：仅当审稿人要求时执行']])
para('创新性核实结论：本轮三项中 S1 成立并采纳；S2/S3 经评估不采纳/备选——继续执行「先核实、成立才采纳」原则。', bold=True)

h('八、产出与文件', 1)
bullet('结果文件：R18_component_nominal_verify.json（名义校验 + 解释字段）、R18_classification_fixed.json（构建版修正分类）')
bullet('脚本：R18_component_verify.py（组装+md5+流式精确匹配）、R18b_reclassify.py（liftOver 重分类）、R18_draw.py（图件）')
bullet('图件：思路BA_组分全量统计定点校验.png')
bullet('仓库累计：91 脚本 / 78 结果文件；Zenodo 309 MB 原始文件与 74 块断点缓存保留于工件目录（可复现）')

doc.save('/workspace/第十八轮_创新性核实_组分全量统计下载与校验_漏洞再分析报告.docx')
print('saved')
