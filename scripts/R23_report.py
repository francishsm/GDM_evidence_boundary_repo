#!/usr/bin/env python3
"""R23 report: 第二十三轮报告."""
from docx import Document
from docx.shared import Pt, Cm, RGBColor
import json

R = '/workspace/GDM_evidence_boundary_repo/results'
bw = json.load(open(f'{R}/R23_bw_triangulation.json'))
ss = json.load(open(f'{R}/R23_susie_summary.json'))

doc = Document()
style = doc.styles['Normal']
style.font.name = 'Calibri'
style.font.size = Pt(10.5)

def h1(t):
    p = doc.add_heading(t, level=1)
    return p

def para(t, bold=False):
    p = doc.add_paragraph()
    r = p.add_run(t)
    r.bold = bold
    return p

def bullet(t):
    doc.add_paragraph(t, style='List Bullet')

# Title
t = doc.add_heading('第二十三轮：精细定位升级、出生体重三角验证与符号错误修正报告', level=0)
para('日期：2026-12-23。本轮无新增外部数据源检索采纳（1000 Genomes phase 3 参考面板为方法性资源）；'
     '核心工作为三项真实跑数分析与一次重要的主稿符号错误修正。', bold=True)

h1('一、重要修正：第 21 轮主稿插入段 CDKAL1 方向表述错误（已修正）')
para('核查中发现第 21 轮插入主稿的胎盘重量段落存在符号错误：CDKAL1 rs9348441 胎儿基因型胎盘重量效应对齐后 β 实为 '
     '−0.0237（P=9.44×10⁻⁵），与发现队列母体血糖效应（Gu2025 全量统计 β=+0.2529，P=6.68×10⁻⁴⁶）方向相反，'
     '而非原稿所写「+0.0237，both direction-concordant」。第二十一轮报告同句一并修正。')
para('修正后的生物学解读反而更一致：同一 T2D/GDM 风险等位在胎儿基因型下同时降低胎盘重量（−0.0237）与出生体重'
     '（−0.0503，P=2.33×10⁻³⁰，Warrington 2019 全基因组显著），符合「胎儿胰岛素分泌能力→生长限制」机制，'
     '并在变异水平重现发现队列「母体暴露 vs 胎儿基因型」相反架构。')
para('主稿改动：① 符号与方向句更正；② 新增出生体重三角验证与精细定位两句组（见下）；'
     '③ Data availability 无需再更新（EGG 出生体重数据源第 14 轮已列）。主稿全文一致性校验通过（249 段/7 表）。')

h1('二、① CDKAL1/GLIS3 × 出生体重三角验证（真实跑数）')
para('方法：三性状区域级交叉（±500kb，GRCh37 核实一致），EGG 出生体重文件分隔符为「空格+TAB+空格」，'
     '全部字段 strip 后按 rsID（胎儿）/位置（母体，无 rsID 列）连接，所有符号统计统一对齐到发现队列效应等位基准。')
tbl = doc.add_table(rows=1, cols=2)
tbl.style = 'Light Grid Accent 1'
hdr = tbl.rows[0].cells
hdr[0].text = '指标'
hdr[1].text = '结果'
rows = [
    ('CDKAL1 lead 在胎儿出生体重', 'P=2.33×10⁻³⁰，β=−0.0503（与胎儿胎盘重量 β=−0.0237 同向）；区域 Bonferroni 显著 SNP 347 个，最优 P=1.16×10⁻³¹'),
    ('区域三性状相关（CDKAL1，n=1,746）', 'GDM vs 胎盘重量 ρ=−0.425；GDM vs 出生体重 ρ=−0.561；胎盘重量 vs 出生体重 ρ=+0.535（P=1.3×10⁻¹²⁹）——两个胎儿表型高度一致、共同与母体血糖效应相反'),
    ('GLIS3 lead 在母体出生体重', '名义 P=1.98×10⁻⁴（β=−0.0115）；区域 Bonferroni 显著 3 个（最优 P=3.08×10⁻⁷，距 lead 68kb）'),
    ('区域三性状相关（GLIS3）', '均为弱相关（|ρ|≤0.11），提示 9p 区域中欧 LD 标记分歧，尽管 lead 级方向一致'),
]
for a, b in rows:
    c = tbl.add_row().cells
    c[0].text = a
    c[1].text = b
para('结论：「GDM 风险等位（母体）→血糖升高 vs 同一等位（胎儿）→胰岛素分泌受限→胎盘与胎儿生长双重受限」的相反方向三角在独立欧洲数据中完整成立，'
     '与 CDKAL1 的胰岛 β 细胞功能文献叙事一致；第 21 轮「胎儿胰岛素介导胎盘生长」表述已同步修正为「胎儿胰岛素介导生长限制」。')

h1('三、② SuSiE-RSS 精细定位与 credible set 级跨表型升级（真实跑数）')
para('方法：1000G phase3 v5b（GRCh37）远程 BGZF 定点提取 chr6/chr9 区域全部变异基因型'
     '（EUR n=503，EAS=CHB+CHS n=208）；Gu2025 全量统计经 GRCh38→GRCh37 liftOver 后按位置连接、'
     '等位显式核对、MAF 1%–99% 过滤、剂量对齐效应等位（含残差 AF 方向核查）。'
     '修复三处方法学问题：1000G ID 列缺失改位置匹配；窗口右半缺失（lead 坐标笔误）重提取；剂量矩阵 NA 行剔除。')
tbl2 = doc.add_table(rows=1, cols=2)
tbl2.style = 'Light Grid Accent 1'
hdr = tbl2.rows[0].cells
hdr[0].text = '指标'
hdr[1].text = '结果'
rows2 = [
    ('Gu GDM 精细定位（EAS LD）', 'CDKAL1：单一 95% CS（8 SNP，PIP 加权 lead rs9368222，含 rs9348441，purity 0.98）；GLIS3：单一 95% CS（4 SNP，lead 即发现 lead rs10758593，purity 0.96）'),
    ('EGG 胎盘重量精细定位（EUR LD）', '两区域 95% 覆盖度下均无可信集（区域最大 |z| 过小 + 503 样本参考 LD 噪声）——coloc.susie 可信集级比较因此不可行，如实降级'),
    ('CS 证据富集（替代方案）', 'Gu 95% CS 内变异的胎盘重量证据显著富集：CDKAL1 胎儿 -log10P 中位数 3.89 vs 背景 0.65（Mann-Whitney P=5.96×10⁻⁶）；GLIS3 母体 2.36 vs 0.35（P=7.0×10⁻⁴）→ 跨表型一致性从 lead 级升级到 credible set 级'),
    ('LD 参考敏感性（阴性对照）', '发现统计改用错配 EUR LD：IBSS 不收敛且退化为多个单 SNP CS（PIP=1）——CDKAL1 4/4、GLIS3 2/2；祖先匹配 LD 的必要性得到直接演示'),
    ('跨性状 z 相关', 'CDKAL1：signed ρ=−0.457（母胎相反架构）、|z| ρ=+0.390；GLIS3：signed ρ=+0.051、|z| ρ=+0.017（区域级弱一致）'),
]
for a, b in rows2:
    c = tbl2.add_row().cells
    c[0].text = a
    c[1].text = b

h1('四、③ N2 五祖先验证进度')
para('断点下载在本轮恢复（沙箱休眠曾中断，96/433 块），当前继续后台推进；验证脚本就绪，完成后即可执行五祖先 lead 级验证。')

h1('五、漏洞台账更新')
tbl3 = doc.add_table(rows=1, cols=3)
tbl3.style = 'Light Grid Accent 1'
hdr = tbl3.rows[0].cells
hdr[0].text = '编号'
hdr[1].text = '状态'
hdr[2].text = '说明'
led = [
    ('R21 符号错误（新发现，已闭环）', '已修正', '主稿与第 21 轮报告的 CDKAL1 胎儿方向表述；修正后叙事更强（母胎相反架构三角完整）'),
    ('R3 基因指派', '部分修复', 'CDKAL1/GLIS3 发现信号精细定位至单一 95% CS，且 CS 内变异携带独立跨表型证据'),
    ('R1/R4 胎盘机制', '再加固', '出生体重三角验证 + CS 级证据富集；机制方向修正为「胎儿胰岛素介导生长限制」'),
    ('R2 正向独立复制', '待 N2', '五祖先 meta 下载恢复推进中'),
    ('R6 转化排序 / N3 细胞分辨率', '未变', '维持既有边界表述'),
]
for a, b, c in led:
    cc = tbl3.add_row().cells
    cc[0].text = a
    cc[1].text = b
    cc[2].text = c

h1('六、方法边界（不变）')
bullet('欧洲 EGG 数据与发现队列样本不重叠，但祖先不同：所有跨表型比较为描述性、假设生成，不构成独立复制。')
bullet('精细定位基于 208 样本 EAS 参考 LD，CS 内 PIP 分布仅供参考；LD 面板规模局限已在文中如实标注。')
bullet('Gu2025 已发表 lead 表 BETA_M_ADJ（0.0510）与全量统计 β（0.2529）量纲不同（模型调整差异），方向一致；本轮对齐分析统一采用全量统计基准。')

h1('七、交付物')
bullet('主稿：投稿稿件_Frontiers英文稿_审稿终版.docx（3.16 节符号修正 + 精细定位/三角验证句组，校验通过）')
bullet('图件：思路BF_精细定位CS跨表型证据富集.png')
bullet('结果：R23_bw_triangulation.json、R23_susie_summary.json、R23_susie_coloc.rds')
bullet('脚本：R23a_ld_panel.py、R23b_bw_cross.py、R23c_susie_coloc.R、R23d_summary.R、R23_draw.py、make_posmap（辅助）')

doc.save('/workspace/第二十三轮_精细定位升级与出生体重三角验证报告.docx')
print('saved report')
