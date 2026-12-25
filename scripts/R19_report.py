#!/usr/bin/env python3
"""R19: 第十九轮报告 - 漏洞修补与主线逻辑严密性."""
import json, os, datetime
from docx import Document
from docx.shared import Pt, RGBColor

REPO = '/workspace/GDM_evidence_boundary_repo'
R = os.path.join(REPO, 'results')
cls = json.load(open(f'{R}/R18_classification_fixed.json'))
ver = json.load(open(f'{R}/R18_component_nominal_verify.json'))

counts = cls.get('classification_counts_fixed', {})
parts_dir = os.path.join(REPO, 'scripts', 'GCST90861010.tsv.gz.parts')
n_parts = len(os.listdir(parts_dir)) if os.path.isdir(parts_dir) else 0

doc = Document()
st = doc.styles['Normal']
st.font.name = 'Calibri'
st.font.size = Pt(10.5)

def h(text, lv=1):
    p = doc.add_heading(text, level=lv)
    return p

def para(text, bold=False):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.bold = bold
    return p

def table(rows, header=True):
    t = doc.add_table(rows=len(rows), cols=len(rows[0]))
    t.style = 'Light Grid Accent 1'
    for i, row in enumerate(rows):
        for j, cell in enumerate(row):
            c = t.rows[i].cells[j]
            c.text = str(cell)
            if header and i == 0:
                for r_ in c.paragraphs[0].runs:
                    r_.bold = True
    return t

title = doc.add_heading('第十九轮：漏洞修补与主线逻辑严密性', level=0)
para('日期：2026-12-23。性质：对第十八轮后剩余漏洞台账中两项高优先级缺陷的闭环修补，及一项跨祖先验证的渠道打通。本轮不改动主稿（经核查无需改动）。')

h('修补一（R19-fix-1）：两阶段样本重叠表述降级', 1)
para('漏洞回顾：GWAS-by-subtraction（Zhou et al., Genome Medicine 2026）的发现期与复制期均源自 FinnGen 基础样本；第十八轮校验显示复制期 S1 lead 与发现期全量文件统计量近对角一致（42 个共享变异，n=42 个 S1 lead 中 42 个在发现期文件中逐一复核）。「两阶段复制」实为同一样本内的阶段间一致性检验，不能称独立复制。', bold=False)
para('修补动作与结果：', bold=True)
table([
    ['核查对象', '结论'],
    ['主稿（投稿稿件_Frontiers英文稿_审稿终版.docx）', '全文检索确认：主稿的 "two-stage" 指课题自身的 discovery-corroboration 设计；主稿已明确写有 "same-source evidence is not independent" 与 "cross-phenotype replication within one pregnancy cohort is not independent evidence"；主稿所用 FinnGen R13 为独立验证队列（与中国 NIPT 发现队列不同源）。主稿无需改动。'],
    ['R18_component_nominal_verify.json', '解释字段 mtnr1b 中 "replication S1 … confirmed in both stages" 已改写为 "S1 stage-consistency … NOT independent replication"；新增 sample_overlap_warning 字段完整记录该缺陷与表述规范。'],
    ['后续使用规范', '凡引用 GWAS-by-subtraction 两阶段结果，一律表述为 "stage-consistency（阶段间一致性）"；该数据与 FinnGen R13 PheWAS（独立终点）不得混同表述。'],
])

h('修补二（R19-fix-2）：FOXA2/PAX4 组分分类改为「未定」', 1)
para('漏洞回顾：原分类将 FOXA2（发现期非依赖组分名义 P=5.0e-5，未达 5e-8）与 PAX4（变异在组分文件中完全缺失）判为 "not a component GWS locus"，属于把「低功效」误表述为「排除」。')
para('修补动作与结果：', bold=True)
table([
    ['位点', '原分类', '修正后分类', '依据'],
    ['FOXA2', 'not a component GWS locus', 'undetermined (insufficient power)', '名义 P=5.0e-5 未达全基因组显著；不能排除属妊娠特异组分'],
    ['PAX4', 'not a component GWS locus', 'undetermined (no information)', 'rs2233580 在 FinnGen 组分文件中缺失；无法分类，非排除证据'],
])
ps_spec = counts.get('pregnancy_specific', [])
para(f"修正后 11 个 lead 分类计数：妊娠特异组分 {len(ps_spec)}（{'、'.join(ps_spec)}）、T2D 依赖 {len(counts.get('t2d_dependent', []))}、未定 {len(counts.get('undetermined', []))}（{'、'.join(counts.get('undetermined', []))}）。R18_classification_fixed.json 已写入 power_caveat 字段；思路BA 图重绘（FOXA2 显示为蓝色「未定」类别）。")
para('对主线的影响：妊娠特异组分的正向结论（MTNR1B P=1.68e-85、PCSK1 P=6.53e-26）不受影响——两位点均为正向 GWS 判定；「不属任一组分」类别的消失使所有非正向判定统一收敛为「未定」，与「假设生成」定位更一致。')

h('修补三（R19-fix-3）：N2 跨祖先验证渠道打通（进行中）', 1)
para('漏洞回顾：多祖先 GDM meta（GCST90861010，含 SAS/AFR/HIS/EAS/EUR 五祖先统计）自第十三轮起因 EBI 502 + 906 MB 体积限制未获取，SAS/AFR/HIS 跨祖先 lead 级验证空白。')
para('本轮真实进展（全部实测）：', bold=True)
table([
    ['渠道', '探测结果'],
    ['GWAS Catalog REST API v1/v2 summary-statistics', '官方确认已弃用（HTTP 410）；改进版 API 官方声明 coming soon，尚不可用'],
    ['GWAS Catalog FTP 目录', '定位到正确分桶 GCST90861001-GCST90862000/GCST90861010/，文件 GCST90861010.tsv.gz（906,568,445 字节，Accept-Ranges 支持；无 harmonised 版）'],
    ['单连接 HTTPS 速率', '0.06 MB/s（8 MB 实测 133.7 s）；906 MB 需约 4 小时'],
    ['并发策略', '12/8/4 并发均触发 EBI 限流（502 Bad Gateway / IncompleteRead）；2 MB 分块 × 3 并发 × 14 次指数退避稳定推进'],
    ['FTP 协议直连', '实测 0 字节（不可用）'],
    ['当前状态', f'断点下载进行中（{n_parts}/433 块，{n_parts*2} MB 已缓存于 scripts/GCST90861010.tsv.gz.parts/）；流式 rsID 扫描脚本 R19_ancestry_verify.py 就绪（自适应表头，精确匹配 11 个 Gu2025 lead 的五祖先统计量），文件完整后即刻出结果'],
])
para('诚实降级声明：本轮不编造跨祖先结果；N2 维持「入口已打通、下载进行中」状态，断点与脚本保留，任一轮可续跑完成。')

h('漏洞台账更新', 1)
table([
    ['编号', '内容', '更新后状态'],
    ['R18-新① 两阶段样本重叠', 'FinnGen 同源两阶段', '已解决（表述降级完成；主稿经核查无需改动）'],
    ['R18-新② 组分分类功效', 'FOXA2/PAX4 过度排除', '已解决（改「未定」，计数 2/7/2）'],
    ['N2 跨祖先验证', 'SAS/AFR/HIS lead 级验证缺失', '进行中（FTP 入口打通，断点下载 + 验证脚本就绪）'],
    ['R1/R4 胎盘机制', '三源一致负结果', '维持边界（假设生成表述）'],
    ['R2 独立东亚复制', '无独立队列', '维持边界（主稿已有文献级独立性表述）'],
    ['R3 基因指派歧义', 'Hi-C+PWAS 部分缓解', '维持'],
    ['R6 转化排序', '排序仅说明性', '维持'],
    ['N3 细胞分辨率', 'bulk 样本', '维持 QC 层表述'],
    ['R7 仓库 DOI', '需作者凭证', '移交作者'],
])

h('主线逻辑严密性总结', 1)
para('本轮修补未削弱任何已发表主张，反而收紧了两处表述：① 同源两阶段从「复制」降级为「一致性检验」，与主稿既有的 "same-source evidence is not independent" 边界完全对齐；② 低信号位点的分类从「排除」改为「未定」，使所有非正向判定与「假设生成」定位一致。三条既有边界（不声称独立中国复制、H4 先验敏感、不作因果推断）不变；妊娠特异组分正向结论（MTNR1B、PCSK1）不受影响。')

h('产出与可复现性', 1)
para('结果文件：R18_classification_fixed.json（含 power_caveat 与新分类计数）、R18_component_nominal_verify.json（含 sample_overlap_warning）。')
para('脚本：R19_ancestry_dl.py（并发分块断点下载）、R19_ancestry_verify.py（流式 rsID 五祖先扫描）、R19_draw.py（思路BB）。')
para('图件：思路BA（重绘，含「未定」类别）、思路BB（漏洞修补闭环）。')

out = '/workspace/第十九轮_漏洞修补与主线逻辑严密性报告.docx'
doc.save(out)
print('saved', out)
