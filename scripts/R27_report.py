# -*- coding: utf-8 -*-
"""R27: 第二十七轮报告生成."""
import json
from docx import Document
from docx.shared import Pt

doc = Document()
st = doc.styles['Normal']
st.font.name = 'Calibri'
st.font.size = Pt(10.5)

def h(text, lv=1):
    doc.add_heading(text, level=lv)

def para(text, bold=False):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.bold = bold
    return p

def bullet(text):
    doc.add_paragraph(text, style='List Bullet')

R = '/workspace/GDM_evidence_boundary_repo/results'
cond = json.load(open(f'{R}/R27_glis3_conditional_summary.json'))
reg = json.load(open(f'{R}/R27_new_sources_registry.json'))

doc.add_heading('第二十七轮：GLIS3 条件分析完成（单信号归属确立）与新数据源检索登记', level=0)
para('日期：2026-12-23。本轮执行第 26 轮建议②（GLIS3 lead-vs-lead 条件分析）并按「全方位检索新数据」指令完成 6 项资源核查；东亚胎盘 eQTL 与随机血糖 GWAS 两个大文件下载推进中（脚本就绪，结果计入下轮）。', bold=False)

h('一、GLIS3 条件分析（建议②，已完成，R27_glis3_conditional_summary.json）')
bullet('区域提取：chr9:3,790,000-4,800,000（GRCh38，GLIS3 坐标构建版不变）——FG 3,011 / 1hG 2,504 / 2hG 2,505 / HbA1c 4,605 变异 + GDM 侧 Gu2025 母体区域 3,045 变异；LD 面板 1000G CHB+CHS（同窗 4,033 可用变异）。')
bullet('信号标记（P<1e-6）：四性状均无 r²<0.5 的独立信号；FG/1hG/HbA1c 区域零信号；2hG 5 个信号全部为 lead 标记（rs3934283 r²=0.897、rs1574285 r²=0.907、rs4237150 r²=0.928、rs10974438 r²=0.763、rs10814914 r²=0.83），信号间成对 r²=0.717-0.946（单一 LD 块）。注意 2hG 最强标记是 rs3934283（P=1.05e-7）而非 lead 本身——lead 是 CS 代表而非必然最佳标记，如实记录。')
bullet('GDM 侧：73 个区域信号 P<1e-6，rs10758593 即区域最强信号（P=9.57e-17, beta=0.1854），全部信号 |beta|~0.16-0.19 同一单倍型块尺度。')
bullet('结论：GLIS3 妊娠时相特异方向模式（FG/1hG 反向 vs 2hG 一致）是单信号、位点级现象，可归属于 CS lead 信号本身，无邻近独立信号混杂。')
bullet('诚实边界：SuSiE-RSS 在两大祖先列（beta_0/beta_1）上 95% 与 50% coverage 均无 credible set（max |z|=5.11）——记为 uninformative 而非阴性：沉淀文件的逐祖先列是无标签的 MR-MEGA 祖先轴回归系数（非逐祖先 meta 效应），且跨文件等位方向无法保证，正式精细定位归因在该资源上不可辩护；条件推断由 LD 标记分析承载。')

h('二、新数据源检索与核查（6 项）')
bullet('随机血糖 GWAS（Nat Genet 2023, PMID 37679419；GCST90271557，EUR n=458,862，CC0 全量统计）——非妊娠混合餐血糖性状，可独立检验 GLIS3 时相特异模式。下载中（EBI FTP 间歇 502 后恢复，分块续传）。')
bullet('PACE 胎盘 mQTL 资源（2,583 胎盘，9 队列，>44M cis-mQTL，medRxiv 2026 预印本）——streamlit 数据库未公开访问，登记为候选增量。')
bullet('INMA 胎盘 cis-mQTL（Cilleros-Portet 2025 Nat Commun，368 胎盘，214,830 CpG）——仅限交互式 Shiny 浏览，无批量下载入口，登记备查（可对 CS 变异做定点查询）。')
bullet('Juodakis 2023（HMG）胎龄三文件 GCST90268419-21 下载核查：文件为筛选子集（20-24k 行），无我们 11 个 lead 也无 GLIS3/CDKAL1 区域覆盖——不可用，如实拒绝。')
bullet('Pasanen 2023（PLoS Genet）胎龄/SPTB meta GCST90271756/57：文件为 top-10k SNP 子集（Data Availability 明示），不适用 lead 级查找——拒绝。最大胎龄 meta GCST90275117（n=195,555）full_summary_stats_available=False。')
bullet('胎盘 eQTL Zenodo 记录元数据核实：102 EAS 胎盘 + 配套脐带血基因型（MAF≥0.01 过滤）+ 分析脚本包；主文件 1,181,591,888 B 双进程续传中。')

h('三、主稿最小同步（254 段 / 7 表，全部校验通过）')
bullet('3.24 节四性状段追加条件分析句组：区域窗口提取、无独立信号、2hG 信号全部 lead 标记（含成对 r²）、GDM 侧 lead 即最强区域信号、SuSiE 无 CS 的口径边界。')
bullet('全文完整性审计：R21-R27 十一个关键插入点全部在位；rs10758593 出现 9 次、rs9348441 7 次、GCST90861010/11 各 3 次；上标记法 32 段一致。')

h('四、漏洞台账更新')
bullet('R26 建议②（GLIS3 条件分析）→ 已完成：单信号归属确立，GLIS3 作为边界条件位点的表述无需受邻近信号混杂担忧削弱。')
bullet('胎龄维度（妊娠结局交叉）→ 核查后不可用（三个资源分别为子集/无全量/未公开），台账记录为「资源存在但不可执行」，避免无效方向。')
bullet('在途项：东亚胎盘 eQTL（62%，fill3 激进补块中）、随机血糖 GWAS（分块续传中）——两个扫描脚本（R27e_placenta_scan.py / lead 提取）已就绪，到位即跑。')
bullet('R1/R2/R3/R4/N4 维持修复状态。')

h('五、方法坑位记录')
bullet('sed 跨行字符串替换在 Python 脚本上易静默失败（本次 ACC 变量删除不彻底导致 NameError）——脚本改造后必须 ast.parse 验证语法。')
bullet('EBI FTP 间歇 502 期间 HEAD 失败会让分块下载器拿到 SZ=None 崩溃——下载器必须内置 HEAD 断言（assert SZ>10MB）与长程重试（60 次 × 30s）。')
bullet('Streamlit/Shiny 交互式数据库（PACE placental mQTL、INMA mQTL）无批量下载端点——检索阶段需直接核查「可编程访问性」而非仅「公开性」。')
bullet('GWAS Catalog 汇总统计 API 已弃用（HTTP 410）——变体级查询仅剩 FTP 全量文件或 v2 associations 端点。')

h('六、下一轮建议')
bullet('① 胎盘 eQTL lead 级扫描（首选）：11 个 Gu2025 lead + 12 个 CS 变异的 rs 级 eQTL 查询；若 CDKAL1/GLIS3 lead 为胎盘 eQTL，将补上「胎盘机制」最后一块证据链，并可按 R22 流程做 coloc。')
bullet('② 随机血糖 GWAS lead 检查：11 lead 在 n=458,862 EUR 人群的效应——若 GLIS3 rs10758593 在非妊娠混合餐血糖上方向与 2hG 一致而与 FG 相反，将进一步支持「妊娠时相特异」而非「检测时点假象」的解释。')
bullet('③ INMA 胎盘 mQTL Shiny 定点查询（CDKAL1 rs9348441 区域 CpG）作为 eQTL 阴性时的替代证据层。')
bullet('④ 图件：思路BI（图形摘要候选）与思路BJ（Figure 6 候选）决策维持；条件分析为阴性/简单结果，不新增图件。')

doc.save('/workspace/第二十七轮_GLIS3条件分析完成_单信号归属确立与新数据源登记报告.docx')
print('saved report; paras:', len(doc.paragraphs))
