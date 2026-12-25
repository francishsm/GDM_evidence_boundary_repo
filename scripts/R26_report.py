# -*- coding: utf-8 -*-
"""R26: 第二十六轮报告生成."""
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
phewas = json.load(open(f'{R}/R26_glycemic_phewas_summary.json'))
gtex = json.load(open(f'{R}/R26_gtex_signif_local.json'))
chk = json.load(open(f'{R}/R26_cdkal1_distal_enhancer_check.json'))

doc.add_heading('第二十六轮：妊娠血糖四性状 PheWAS、GTEx 漏洞修复（官方文件级）与 CDKAL1 远端增强子核查', level=0)
para('日期：2026-12-23。本轮执行第 25 轮四项建议：① GCST90861011-14 妊娠血糖四性状 PheWAS（已完成）；② CDKAL1 远端指派增强子 vs PCSK1 独立信号核查（已完成，阴性）；③ N4 GTEx 502 复查（已完成，升级为官方文件级验证）；④ 图件决策（思路BJ 新图完成）。另按「全方位检索新数据」新增东亚胎盘 eQTL 全量资源（下载中，见下）。', bold=False)

h('一、检索与数据源（本轮新增 6 项）')
bullet('GCST90861011-14 四文件全部下载完成并 md5 字节数核对：FG 468,564,924 B（5,619,894 变异）、1hG 380,128,865 B、2hG 391,181,367 B、HbA1c 723,392,128 B。与 GCST90861010 同管线同表头（MR-MEGA 五祖先）。')
bullet('GTEx v8 官方 single-tissue cis-eQTL 打包文件（GTEx_Analysis_v8_eQTL.tar, 1,562,828,800 B, 49 组织 × egenes/signif 两文件）——绕开间歇故障的 portal API。')
bullet('东亚胎盘 eQTL 全量统计（Kim & Choi, Zenodo 10243341 v3, 102 例 EAS 胎盘, Final.v1.0.fetus.eQTL.summary.statistics.with.finemapping.txt.gz, 1,181,591,888 B）——主线「胎盘机制」缺口的首个直查资源，双进程分块下载中（约 47%），结果计入下轮。')
bullet('GWAS Catalog gene 页核查：DCDC2 全部 52 条既往 GWAS 关联（认知/信息处理速度/eGFR）零糖代谢信号。')
bullet('R26a GTEx portal v2 API 全组织复查 12 CS 变异 → 判定无效并打标（见方法坑位）。')
bullet('四性状 lead 提取 JSON ×4、歧义变异 EAF 补扫 JSON、方向汇总 JSON。')

h('二、真实跑数结果（三项）')
para('① 妊娠血糖四性状 lead 级 PheWAS（R26_glycemic_phewas_summary.json，主稿 3.24 新段）', bold=True)
bullet('8/11 lead 可检出（rs2233580 四文件全缺；rs149336329 仅 HbA1c）；等位对齐用链补齐映射 + 三个回文变异（rs4148646 C/G、rs10487796 A/T、rs9348441 A/T）EAF 最近匹配仲裁——两个变异的朴素链向读法被反转（rs9348441 FG/1hG/HbA1c、rs10487796 FG），为方法学关键边界。')
bullet('经典血糖通道模式（效应等位升高血糖）：MTNR1B rs10466351 三血糖性状全基因组显著且方向一致（FG P=1.21e-17 3/4、1hG P=1.91e-17 3/3、2hG P=1.91e-17 4/4）；PCSK1 rs2882298（FG 1.21e-17 3/4；1hG 3/4；2hG 3/4）；CDKAL1 rs9348441 FG P=6.08e-8 方向 4/4 一致、HbA1c 3/4；rs6113722 三性状 3/4。')
bullet('边界发现：GLIS3 rs10758593 效应等位 2hG 一致（P=1.15e-5, 3/3）但 FG/1hG 反向或混合（1/3、1/2）——妊娠时相特异模式，支持 GLIS3 作为边界条件而非经典血糖通道位点（与 4.1 GLIS3 并置段呼应）。')
bullet('口径边界（如实披露）：四文件总体 beta 列全 #NA；beta_0..3 无标签 4 列对 5 祖先且小祖先发散（|beta|>1 剔除）；HbA1c n=7-10k 功效有限；本分析与 3.22 五祖先 GDM meta 同属一个研究家族，是内部表型分解而非独立重复。')
para('② N4 漏洞修复（GTEx 甲状腺 eQTL 升级为官方文件级验证，R26_gtex_signif_local.json）', bold=True)
bullet('发现 portal v2 API 大面积间歇故障（502/404 交替），R26a 全组织复查的 200+空响应不可信 → 打标 INVALID。')
bullet('改用官方 GTEx_Analysis_v8_eQTL.tar 本地精确 variant_id 扫描：GLIS3 4/4 CS 变异（rs10758593、rs6476839、rs4237150、rs10116772）均为甲状腺显著 eQTL（P=1.77-2.62e-5，slope -0.136~-0.140 同向；rs4237150 为新增检出——第 24 轮 API 502 未覆盖）；CDKAL1 8/8 CS 变异在 49 组织 signif eQTL 零命中——官方文件级真阴性确认。')
bullet('主稿同步：3.16 节与 4.1 GLIS3 边界段的「2/4 甲状腺 eQTL」表述已更新为 4/4 官方验证（254 段 / 7 表校验通过）。')
para('③ CDKAL1 远端指派增强子核查（建议②，R26_cdkal1_distal_enhancer_check.json）', bold=True)
bullet('胰岛 pcHi-C 中 CDKAL1 启动子唯一高置信远端指派增强子 chr6:24,207,580-24,208,332（GRCh38）落在 DCDC2 基因体内；与 PCSK1（chr5:95.7-96.1 Mb）跨染色体无重叠可能。')
bullet('DCDC2 区域既往 GWAS 全为认知/神经发育 + eGFR，零糖代谢信号 → 阴性核查记录为边界强化：CDKAL1 CS 变异的「非胰岛内在机制」解释进一步加固，PCSK1 独立信号结论不受影响。')

h('三、主稿最小同步（254 段 / 7 表）')
bullet('3.24 节：插入四性状 PheWAS 段（含 EAF 仲裁方法边界、经典通道模式、GLIS3 时相特异例外、非独立披露）。')
bullet('3.16 节与 4.1 节：甲状腺 eQTL 表述更新为 4/4 官方验证。')
bullet('图件：思路BJ_妊娠血糖四性状PheWAS方向一致性.png（A 显著性 / B 方向一致性热图）。')

h('四、漏洞台账更新')
bullet('N4（GTEx variant 端点部分 502）→ 已修复：升级为官方 signif 文件全组织本地扫描，GLIS3 4/4 检出、CDKAL1 全组织真阴性；API 复查结果打标 INVALID 存档。')
bullet('新增边界条目：回文变异等位对齐的 EAF 仲裁方法（两个变异朴素读法被反转）——已写入主稿。')
bullet('R2 维持修复状态（第 25 轮）；R1/R3/R4 维持加固状态。')

h('五、方法坑位记录')
bullet('GTEx portal v2 API 会在大面积故障期返回 200+空响应体——「查询成功但零行」不可作为真阴性证据；负结果必须落到官方批量文件本地扫描级验证。')
bullet('跨面板等位对齐中，A/T 与 C/G 型变异（回文位点）的链补齐映射有内在歧义，必须用 EAF 最近匹配仲裁；本次仲裁改变了 2 个变异的方向结论（rs9348441 FG 从 0/4 反转为 4/4）。')
bullet('MR-MEGA 沉淀文件的总体 beta 列全 #NA（四性状与 GDM 一致），关联检验 P 列（p_value）可用；逐祖先列无标签。')
bullet('GWAS Catalog REST v2 区间查询参数不生效（返回全表）；gene 页 HTML 是更稳的基因级关联核查入口。')
bullet('static-content.springer.com 对无 Referer 直链返回 GCS 403；MOESM 扩展名需从文章页 HTML 解析（MOESM3 实为 .xlsx）。')

h('六、胎盘 eQTL 与下一轮建议')
bullet('东亚胎盘 eQTL 全量（1.18 GB）下载中（约 47%，Zenodo 限速 ~4 MB/min，双进程断点续传）：到位后将做 11 lead + 37 SD4 lead 的 rs 级/区域级胎盘 eQTL 交叉——这是主线「胎盘机制」叙事的首个直查资源，也是与 3.16 胎盘重量正交框架的自然延伸。')
bullet('① 胎盘 eQTL 交叉（下轮首项，下载已沉没成本）；② 若 GLIS3 时相特异模式（FG/1hG 反 vs 2hG 同）在区域级亦成立，可考虑对 GLIS3 区域做 lead-vs-lead 条件分析以排除邻近信号混杂；③ 思路BI（五祖先验证三面板）与思路BJ（四性状热图）建议分别作为图形摘要与 Figure 6 候选；④ 胎盘 eQTL 若呈现 lead 级信号，coloc 可按 R22 流程复用。')

doc.save('/workspace/第二十六轮_妊娠血糖四性状PheWAS_GTEx官方级修复与CDKAL1远端增强子核查报告.docx')
print('saved report; paras:', len(doc.paragraphs))
