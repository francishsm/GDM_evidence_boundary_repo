# -*- coding: utf-8 -*-
"""R24_report: 第二十四轮报告 docx."""
from docx import Document
from docx.shared import Pt, RGBColor, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
import json

d = Document()
style = d.styles['Normal']
style.font.name = 'Calibri'
style.font.size = Pt(10.5)

def h(txt, lvl=1):
    p = d.add_heading(txt, lvl)
    return p

def para(txt, bold=False, size=10.5):
    p = d.add_paragraph()
    r = p.add_run(txt)
    r.bold = bold
    r.font.size = Pt(size)
    return p

h('第二十四轮：母胎相反架构三角验证、CS 变异功能注释与数据源身份核实', 0)
para('日期：2026-12-23。主线：GDM 证据边界。本轮为第 23 轮三项建议的执行轮（N2 五祖先验证视下载完成情况顺延）。', size=9)

h('一、检索与数据源核实（本轮最重要的严谨性事件）', 1)
para('1. Roadmap Epigenomics EID 身份核实与纠错：最初按记忆使用 E061（胰岛）/E062（胰腺），但在出图前启动身份核实——'
     'GTEx 2017 论文的 Roadmap 映射表（Pancreas→E098）与该记忆冲突，遂通过 ENCODE REST 追溯胰岛参考表观基因组 ENCSR034KRZ，'
     '其 aliases 字段为「roadmap-epigenomics:E087」（描述：REMC Epigenome (Class 4) for Pancreatic Islets）；'
     '进一步核实 E098=ENCSR005DUS（REMC Epigenome (Class 2) for Pancreas）。'
     '结论：胰岛=E087、全胰腺=E098（两重独立来源确认），E061/E062 为错误记忆，若不核实将造成数据源错标——本轮以「先核实创新性/真实性」原则拦截了一次潜在硬伤。'
     '修正后重跑染色质查询，结果与错误版本完全不同（方向反转），说明该核实的必要性。')
para('2. GTEx v8 API：variant 级 singleTissueEqtl 端点部分查询返回 502 Gateway；为此增加带失败标记的复核轮（逐 variant 记录 query_status），'
     '确保「0 命中」仅在查询成功的 variant ID 上判定为真阴性；多等位位点的次要 biallelic 组合存在少量未完成查询（如实记录）。')
para('3. N2 五祖先 GDM meta（GCST90861010，906 MB）断点下载本轮内两次中断（沙箱休眠），已重启断点续传（151→171/433 块），验证脚本就绪，完成后即可执行五祖先 lead 级验证。')

h('二、真实跑数结果（三项）', 1)

h('① 母胎相反架构三角验证图（主稿候选 Figure，R24_triangular_architecture.json）', 2)
para('将三性状 × 母/胎双模型的 lead 级效应统一对齐到发现效应等位（rs9348441 EA=A；rs10758593 EA=A）：')
rows = [
    ('CDKAL1 rs9348441', '+0.2529（P=6.7e-46）', '+0.0132（P=0.039*）', '−0.0237（P=9.4e-5**）', '−0.0053（P=0.14）', '−0.0503（P=2.3e-30***）'),
    ('GLIS3 rs10758593', '+0.1854（P=9.6e-17）', '+0.0176（P=0.0021**）', '+0.0030（P=0.59）', '−0.0115（P=2.0e-4**）', '−0.0212（P=6.2e-8***）'),
]
tb = d.add_table(rows=3, cols=6)
tb.style = 'Table Grid'
hdr = ['位点', 'GDM 母体血糖 (n=79,869)', '胎盘重量·母体 (61,228)', '胎盘重量·胎儿 (65,405)', '出生体重·母体 (197,948)', '出生体重·胎儿 (297,350)']
for i, x in enumerate(hdr):
    tb.rows[0].cells[i].text = x
for ri, row in enumerate(rows):
    for ci, x in enumerate(row):
        tb.rows[ri + 1].cells[ci].text = x
para('*P<0.05；**P<0.0025（Bonferroni，20 检验）；***P<1e-6。数据来源：GDM=Gu2025 全量统计（GRCh38→37 liftOver）；'
     '胎盘重量=EGG 2023（第 21 轮）；出生体重=EGG 2019（本轮补齐 maternal 文件 ea=T 翻转与 GLIS3 pos37 join）。', size=9)
para('核心结论：CDKAL1 呈完整的「母体暴露↑ / 胎儿基因型↓」相反架构（GDM β=+0.2529 vs 胎儿 PW β=−0.0237、胎儿 BW β=−0.0503），'
     '且区域级两胎儿表型同向（ρ=+0.535，P=1.3e-129）、共同与母体血糖反向（ρ=−0.425/−0.561）；'
     'GLIS3 呈「母体机制候选」谱（母体 PW 同向，胎儿模型无信号，出生体重弱负）。'
     'GLIS3 胎儿出生体重 β=−0.0212（P=6.2e-8）为本轮新发现的全基因组显著信号，主稿文字已同步。')

h('② CS 变异胰腺染色质注释（R24_cs_functional_annotation.json）', 2)
para('Roadmap 15 核心模型（GRCh37，EID 双重核实）：CDKAL1 95% CS 8 变异在全胰腺 8/8 活跃态（5_TxWk/7_Enh），'
     '胰岛中 2/8 活跃（rs9350271 落于胰岛增强子 7_Enh、rs4710941 弱转录态）；'
     'GLIS3 95% CS 4 变异在胰岛 4/4 活跃，其中 3/4 命中启动子/TSS 侧翼（1_TssA、2_TssAFlnk）——'
     '两基因 CS 变异均位于胰腺相关活跃调控染色质；GLIS3 信号在胰岛呈启动子近端特征，CDKAL1 信号呈全胰腺弱转录/增强子谱。')

h('③ GTEx v8 eQTL 交叉（带查询失败标记的复核轮）', 2)
para('查询成功的 variant ID 上：CDKAL1 CS 8 变异在 GTEx v8 全部组织无显著 eQTL（真阴性，与「非经典 eQTL 介导」一致）；'
     'GLIS3 CS lead rs10758593（PIP=0.415）与 rs6476839 为 GLIS3 甲状腺显著 eQTL（P=1.5e-5/1.2e-5，NES<0），'
     '提示部分 GLIS3 信号可能经甲状腺等非胰腺组织外推——与既往 GLIS3 多组织表达谱一致，作为边界信息如实记录。')

h('三、主稿最小同步', 1)
para('3.16 节胎盘重量/精细定位段落追加 CS 功能注释句组（E087/E098 染色质 + GTEx eQTL + 降级表述 descriptive and hypothesis-generating）；'
     '全文校验通过（249 段 / 7 表不变；新增句含 ×10⁻⁵ 上标格式与全文一致）。本轮未改动主稿其它部分。')

h('四、漏洞台账更新', 1)
rows2 = [
    ('R2 正向复制', '五祖先 GDM meta 下载中（171/433 块）；完成后执行 lead 级验证（脚本就绪）', '推进中'),
    ('R1/R4 胎盘机制', '第 23 轮 CS 富集 + 本轮 CS 胰腺/全胰腺染色质注释与出生体重三角 → 五维→六维正交框架', '再加固'),
    ('R3 基因指派', 'CDKAL1 CS 8 变异全部为 CDKAL1 内含子；GLIS3 CS 命中 GLIS3 甲状腺 eQTL 与胰岛启动子染色质', '部分修复'),
    ('R6 转化排序', '无本轮变更（第 22 轮已完成 CDKAL1 tier A 叙事）', '维持'),
    ('新 N4（本轮识别）', '多等位 CS 变异的 GTEx 部分 biallelic 组合查询未完成（502）；不影响 Bonferroni 级结论，下轮可换 Ensembl eQTL 端点补齐', '新记录'),
]
tb2 = d.add_table(rows=len(rows2) + 1, cols=3)
tb2.style = 'Table Grid'
for i, x in enumerate(('漏洞/维度', '本轮状态', '判定')):
    tb2.rows[0].cells[i].text = x
for ri, row in enumerate(rows2):
    for ci, x in enumerate(row):
        tb2.rows[ri + 1].cells[ci].text = x

h('五、方法坑位记录', 1)
for s in [
    'Roadmap EID 记忆（E061=胰岛）与 GTEx 2017 映射表冲突 → 通过 ENCODE aliases 字段（roadmap-epigenomics:E087）双重核实纠错；修正后染色质查询结论方向反转，证明「先核实」原则的必要性。',
    'GTEx API v2：基因级端点持续 502，variant 级端点部分 502；以逐查询失败标记区分真阴性 vs 查询失败。',
    'EGG maternal BW 文件无 rsID 列（SNP 为 chr:pos:ref:alt），且 ea 列可为 T 等非发现等位——按列头显式对齐并翻转（CDKAL1 母体 BW β=+0.0053(T)→−0.0053(A)）。',
    'matplotlib 手动 set_ylim 后 scatter 触发 autoscale 覆盖布局 → set_autoscale_on(False) 显式关闭。',
]:
    para('• ' + s, size=9.5)

h('六、下一轮建议', 1)
for s in [
    '① N2 下载完成后立即执行五祖先 lead 级验证（R19_ancestry_verify.py 就绪），这是修复 R2 的最后一块。',
    '② CDKAL1 胰岛增强子变异 rs9350271（islet 7_Enh）可与胰岛单细胞 ATAC/sc-eQTL 或 Capture-C 数据交叉，检验其靶基因是否为 CDKAL1 本身或邻近基因。',
    '③ GLIS3「甲状腺 eQTL + 胰岛启动子染色质」双证据值得在讨论中单独一小段处理（母体机制候选 vs 非胰腺外推边界的并置）。',
    '④ 若 N2 验证结论成立，可将「母胎相反架构」三角图（思路BG）作为主稿候选 Figure（Figure 4 或图形摘要更新）正式纳入。',
]:
    para('• ' + s, size=9.5)

out = '/workspace/第二十四轮_母胎相反架构三角验证与CS功能注释报告.docx'
d.save(out)
print('saved', out)
