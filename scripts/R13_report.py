# -*- coding: utf-8 -*-
"""R13 report: innovation audit, rare data, tissue-layer & external test-set results, residual vulnerabilities."""
import json
from docx import Document
from docx.shared import Pt, RGBColor

D = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r13"
OUT = "/workspace/第十三轮_创新性核实_罕见新数据与漏洞再分析报告.docx"
qt = json.load(open(f"{D}/R13_pregnancy_qt.json"))
gm = json.load(open(f"{D}/R13_godmc_mqtl.json"))
nv = json.load(open(f"{D}/R13_external_novel.json"))

doc = Document()
st = doc.styles["Normal"]
st.font.name = "Microsoft YaHei"; st.font.size = Pt(10.5)


def h(txt, level=1):
    doc.add_heading(txt, level=level)


def p(txt):
    doc.add_paragraph(txt)


def table(headers, rows):
    t = doc.add_table(rows=1, cols=len(headers))
    t.style = "Light Grid Accent 1"
    for i, x in enumerate(headers):
        t.rows[0].cells[i].text = str(x)
    for r in rows:
        c = t.add_row().cells
        for i, x in enumerate(r):
            c[i].text = str(x)
    return t


h("第十三轮：先核实创新性、罕见新数据、组织分层与外部测试集漏洞再分析", 0)
p("日期：2026-12-22　目标期刊：Frontiers in Endocrinology　原则：先核实创新性，成立才采纳；不编造、真实跑数、诚实降级。")

h("一、上一轮建议的创新性核实（先核实，成立才采纳）", 1)
p("上一轮唯一明确的提升建议是：把「β 差 z 独立性诊断」提炼为可复用的公开 sumstats 样本重叠鉴别流程，"
  "与先验无关 BF4/BF3、母胎 DINGO 归因合并成「方法学三件套」，将论文升级为「可操作的证据审计框架」。"
  "本轮先做文献与方法的严格核实，结论是【不成立，不采纳为新方法学创新点】。")
table(["已有先例", "核心统计量/方法", "与本轮「β差z」的关系"], [
    ["Chen et al., Eur J Hum Genet 2017 (PMC5159754)",
     "λmeta = (β1−β2)²/(σ1²+σ2²)，用全基因组 LD 独立 SNP 的 T 统计量中位数 / χ²₁中位数(0.455) 判定队列重叠(λmeta<1)或异质性(>1)",
     "与 β差z 完全等价（即其平方）；且用全基因组中位数而非 11 个 lead，稳健性更高"],
    ["LeBlanc et al., BMC Genomics 2018",
     "基于重叠样本数估计 cor(β̂1,β̂2)，做去相关变换 C^(−1/2) z",
     "已给出重叠相关估计与校正"],
    ["Frontiers in Genetics 2026 (10.3389/fgene.2026.1728494)",
     "delta-zscore = (β1−β2)/√(se1²+se2²)，并用低 LD SNP 估计 ρ 修正协方差",
     "与 β差z 同一公式，且补了协方差修正"],
    ["Bulik-Sullivan 2015 LDSC；GNOVA；MiXeR",
     "双变量 LDSC intercept 吸收样本重叠；GNOVA 用遗传相关度推广重叠",
     "全基因组层面标准样本重叠工具"],
])
p("裁决：若把 β差z 写成原创「样本重叠鉴别流程」会被审稿人直接指出重复发明 2017 年的 λmeta。"
  "因此本轮将其降级为【引用已有标准的 QC 应用】，仅写入方法说明/response，不列入创新点。"
  "这也印证了用户「先核实创新性、成立才采纳」的必要性。")

h("二、换角度、换关键词检索到的罕见新数据源与结局", 1)
p("检索角度：① 跳出 EAS/EUR，寻找 GenDiP 2026 含南亚 SAS、非洲混血 AFR、拉美混血 HIS 的多祖先 meta；"
  "② 妊娠期定量糖代谢性状（FPG/1hG/2hG/HbA1c）按祖先分层 sumstats；③ 独立血液甲基化 QTL（GoDMC）；"
  "④ 2026 年正式发表论文中独立于主稿 11 lead 的新 GDM 位点作为外部测试集；⑤ UQ eSpace / PACE / Roadmap 等罕见源。")
table(["数据源（角度）", "规模/内容", "结局", "对应漏洞"], [
    ["GenDiP 祖先特异妊娠期定量性状 GCST90841458–465",
     "FPG/1hG/2hG/HbA1c × EAS/EUR 共 8 个 harmonised tabix 文件（n=1,586–30,188）",
     "真实下载+稀疏 BGZF 定点跑数", "R1/R4/R6"],
    ["GoDMC cis-mQTL API (mqtldb.godmc.org.uk)",
     "全血 n=27,229、35 队列，61 条 lead 级 cis 关联 + 区域 mQTL",
     "真实 API 查询+跑数", "R1/R4（组织对照）"],
    ["Nat Commun 2026 Table 1 七个新 GDM lead",
     "GPR61/RREB1/RNF144B/RGS17/GPSM1/CDC123/SLCO4A1，MR-MEGA 多祖先新发现",
     "真实跑数（Gu2025 + GoDMC）", "R6（外部测试集）"],
    ["GenDiP 多祖先 GDM meta GCST90861010",
     "906 MB，含 SAS/AFR/HIS/EAS/EUR；非 tabix、未排序",
     "EBI 频繁 502 + 体积限制，诚实降级", "N2（新识别）"],
    ["UQ eSpace 原始仓库 (rdm.uq.edu.au / espace.library.uq.edu.au)",
     "多祖先与 DINGO 原始文件",
     "Cloudflare 人机验证，诚实降级", "R4/N2"],
    ["GoDMC 区域 best-CpG 近似 coloc",
     "区域 API 偶发超时 + rsID/坐标对齐稀疏",
     "如实降级，不以近似结果下结论", "R1/R4"],
])

h("三、真正跑出的新结果", 1)
h("3.1 独立血液 cis-mQTL：普遍存在，与胎盘分子层形成组织分层对照", 2)
rows = []
for r in gm["leads"]:
    b = r["best_cis"][0] if r["best_cis"] else {}
    rows.append([r["gene"], r["rsid"], r["n_cis"], r["n_cis_gws"],
                 ("<1e-300" if b.get("p") == 0 else f"{b.get('p'):.2e}") if b.get("p") is not None else "NA", b.get("cpg") or "NA"])
p(f"GoDMC 全血 cis-mQTL：{gm['summary']['n_with_cis_gws']}/11 lead 有至少一个 GWS(p<5e−8) cis-mQTL，"
  f"共 {gm['summary']['total_cis_assocs']} 条 lead 级 cis 关联。对照第 11 轮胎盘先验无关 BF4/BF3 7/7<1 与第 12 轮 PLOS 胎盘 eQTL/mQTL 0/11 命中，"
  "构成「血液甲基化信号普遍、胎盘分子共定位稀缺」的组织分层证据边界。")
table(["基因", "lead", "cis 关联数", "GWS cis 数", "最强 P", "CpG"], rows)
p("边界：全血 mQTL 不等于胎盘甲基化，也不能证明机制；它只说明 lead 位点存在可复制的体细胞调控效应，"
  "从反面强化「不能把血液/汇总层信号直接外推为胎盘 causal 机制」。已有文献（IJWH 2025/2026）已用 GoDMC+SMR 做 GDM 多组学，"
  "故本轮不声称 mQTL 方法原创，而是作为证据边界的组织对照层。")

h("3.2 七个独立新 GDM lead 的外部测试集（针对 R6 外部效度）", 2)
rows = []
for r in nv["leads"]:
    g = r["gu2025"]
    rows.append([r["gene"], r["rsid"], r["anc"],
                 f"{r['beta_aligned']:+.4f}" if r["beta_aligned"] is not None else "NA",
                 f"{g['p']:.2g}" if g else "NA", r["n_cis_gws"],
                 ("<1e-300" if r["best_mqtl_p"] == 0 else f"{r['best_mqtl_p']:.1e}") if r["best_mqtl_p"] is not None else "NA"])
s = nv["summary"]
p(f"在 Gu2025 中国 GDM 中可评估 {s['n_evaluable_in_Gu2025']}/7：{s['n_same_direction']}/5 同方向、"
  f"{s['n_nominal_gu']}/5 名义显著(P<0.05)，其中 RREB1、RGS17、CDC123 三个方向一致且名义显著；"
  f"GoDMC 血液 cis-mQTL 支持 {s['n_with_cis_gws_mqtl']}/7。"
  "这是与发现集 11 lead 完全独立的新位点，构成对「跨祖先方向可移植 + 血液甲基化层普遍」模式的真正外部检验。")
table(["基因", "rsID", "报告祖先", "Gu2025 β(对齐)", "Gu2025 P", "GWS cis-mQTL", "最强 mQTL P"], rows)

h("3.3 妊娠期定量性状 lead 级复制（GenDiP EAS/EUR，稀疏 BGZF 定点抓取）", 2)
traits = ["FPG_EAS", "FPG_EUR", "OGTT1h_EAS", "OGTT1h_EUR", "OGTT2h_EAS", "OGTT2h_EUR", "HbA1c_EAS", "HbA1c_EUR"]
rows = []
for t in traits:
    td = qt["traits"].get(t, {})
    ok = [r["traits"][t] for r in qt["leads"] if r["traits"].get(t, {}).get("status") == "OK"]
    if ok:
        rows.append([t, td.get("desc", ""), len(ok),
                     sum(x["same_direction"] for x in ok), sum(x["nominal_p_lt_05"] for x in ok),
                     sum(x["gws_p_lt_5e8"] for x in ok),
                     round(sum(x["z_diff_vs_Gu"] for x in ok)/len(ok), 3),
                     f"{td.get('bytes_downloaded',0)/td.get('total_bytes',1)*100:.2f}%"])
    else:
        rows.append([t, td.get("desc", ""), "FAIL", "-", "-", "-", "-", td.get("error", "NA")[:60]])
p("方法：只读 tbi 线性索引定位的 BGZF 物理块，每个性状仅下载约 0.3–0.8 MB（占全文件 <0.5%），"
  "避免 1.5 GB 全量下载；对 EAS 性状另算与 Gu2025 的 β 差 z。")
p("重要口径边界：表中 z_diff 为跨表型比较（GDM 二分类 log-OR vs 妊娠期定量血糖 β，量纲不同），"
  "其均值 3–6 反映的是效应量纲差异，【不能】按同表型样本重叠诊断（独立期望半正态均值≈0.798）解读；"
  "样本重叠判定只适用于同表型同祖先（如第 12 轮 GenDiP EAS GDM vs Gu2025 GDM）。因此本表只用方向一致性与名义/全基因组显著性做复制判断。")
table(["性状", "队列", "可评估", "同方向", "P<0.05", "P<5e−8", "z_diff均值", "下载占比"], rows)

# per-lead detail for successful traits
h("3.4 逐 lead 明细（成功抓取的妊娠期定量性状）", 2)
drows = []
for r in qt["leads"]:
    cells = [r["gene"], r["rsid"]]
    for t in traits:
        x = r["traits"].get(t, {})
        if x.get("status") == "OK":
            cells.append(f"{x['beta_aligned']:+.3f}(P={x['p']:.1g})")
        else:
            cells.append("NA")
    drows.append(cells)
table(["基因", "lead"] + traits, drows)

h("四、主稿一致性核对", 1)
p("主稿（248 段/7 表/10 图，中文残留 0）在 P198 已论述「pregnancy-specific signal is scarce」、"
  "P189 已用 GenDiP DINGO 条件母胎效应、P197 已声明 GenDiP EAS 独立于深圳发现队列。"
  "本轮新增的独立血液 mQTL 组织对照、7 个新 lead 外部测试集与妊娠期定量性状 lead 级检验，"
  "均与此边界一致，且为 response to reviewers 提供全新加固材料；主稿数据与结论无需改动。"
  "若作者希望纳入，可在补充材料新增一节「Independent molecular-layer and external-locus audit」。")

h("五、修复后的剩余漏洞（重排）", 1)
table(["编号", "漏洞", "严重度", "本轮进展/边界"], [
    ["R1", "胎盘分子共定位无先验无关支持（11轮 7/7 BF4/BF3<1；12轮 PLOS 0/11）", "中",
     "本轮新增全血 GoDMC 10/11 GWS cis-mQTL，形成组织分层对照；但血液≠胎盘，胎盘机制仍无稳健证据，仍为假设生成"],
    ["R3", "L2G/coloc 基因指派歧义，无实验验证", "中",
     "外部新位点与血液 mQTL 确认位点层面可复制，但不能单独指派因果基因"],
    ["R4", "机制层薄弱；单细胞定量来自 HPA 而非真实 scRNA-seq 计数", "中",
     "UQ eSpace 人机验证、PACE 登录墙、Roadmap DNase 443 MB、区域 mQTL coloc 均如实降级；仍无胎盘湿实验/单细胞计数支持"],
    ["R6", "转化排序外部效度无统计显著性（ρ=0.52, P=0.101）", "中低→部分缓解",
     "新增 7 个独立发现的新 GDM lead 作为外部测试集（4/5 名义复制、6/7 血液 mQTL），但不等于转化排序的外部效度已获显著验证"],
    ["R2", "Stage-2「不同 PMID」≠「不同队列」", "中低", "主稿已按文献级 independence 表述，边界清晰"],
    ["R7", "代码仓库 DOI 需作者凭证发布", "操作", "GitHub/Zenodo 无凭证，AI 不代生成 DOI"],
    ["N2", "跨祖先 SAS/AFR/HIS 未见 lead 级验证（新增识别）", "中低",
     "GCST90861010 906 MB 非 tabix + EBI 502，诚实降级；已在 GenDiP EAS/EUR 双祖先完成独立复制"],
])
p("总判定：主稿仍为可投的「证据边界方法学」论文。三条边界不变：不声称独立中国复制、"
  "H4 先验敏感且无稳健胎盘机制证据、不作因果推断。本轮明确否决了把 β差z 包装为原创方法的建议，"
  "改为以「组织分层证据边界 + 独立新位点外部测试集」细化证据边界。")

h("六、完善/提高/扩展/创新思路（逐条核实创新性后）", 1)
table(["思路", "创新性核实", "裁决"], [
    ["AO. 把 β差z 提炼为可复用样本重叠鉴别流程，与 BF4/BF3、DINGO 合并为方法学三件套",
     "不成立：λmeta(Chen 2017)、delta-zscore(Front Genet 2026)、bivariate LDSC/GNOVA/MiXeR 均已存在",
     "不采纳为创新点；降级为引用标准的 QC 应用"],
    ["AP. 以「血液 mQTL 普遍 vs 胎盘分子层稀缺」组织分层对照深化证据边界",
     "成立（作为实证增量，非方法原创）：既定 11 lead 为锚点的组织分层审计，与已发表 GDM SMR 研究的问题不同；且数据库 2026 年新公开",
     "采纳，写入 response / 补充材料"],
    ["AQ. 用 Nat Commun 2026 的 7 个新独立 lead 做外部测试集",
     "成立：独立发现位点，非发现集延伸，直接针对 R6 外部效度",
     "采纳，写入 response / 补充材料"],
    ["AR. GenDiP 妊娠期定量性状 × 中国 GDM lead 的 lead 级与区域共定位",
     "成立：2026 年新公开的祖先特异妊娠期数量性状，主稿此前未用",
     "采纳（本轮已跑出 lead 级结果）"],
    ["AS. 跨祖先 SAS/AFR/HIS lead 级泛化",
     "成立但当前不可达：906 MB 非 tabix + EBI 502 / UQ 人机验证",
     "暂缓，列为数据可得后的下一步"],
    ["AT. 胎盘单细胞真实计数 / 胎盘 mQTL 共定位",
     "成立但不可达：PACE 登录墙、Roadmap 443 MB、Census X 层 S3 超时",
     "暂缓，诚实降级"],
])
p("交付：报告 第十三轮_创新性核实_罕见新数据与漏洞再分析报告.docx；"
  "图 思路AO_创新性核实与罕见数据源.png、思路AP_妊娠期数量性状与组织分层证据.png、思路AQ_独立新位点外部验证.png；"
  "结果 JSON（R13_pregnancy_qt.json、R13_godmc_mqtl.json、R13_external_novel.json）与脚本已同步至 /workspace/GDM_evidence_boundary_repo/。")
doc.save(OUT)
print("saved", OUT)
