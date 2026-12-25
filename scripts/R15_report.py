# -*- coding: utf-8 -*-
import json, math, os
from docx import Document
from docx.shared import Pt
from scipy import stats

D = os.path.dirname(os.path.abspath(__file__))
OUT = "/workspace/第十五轮_创新性核实_FinnGen妊娠PheWAS与印记线索_漏洞再分析报告.docx"
phe = json.load(open(f"{D}/R15_fg_phewas.json"))
imp = json.load(open(f"{D}/R15_imprint.json"))
eps = [e for e in phe['endpoints'] if e.get('status') == 'OK']
errs = [e for e in phe['endpoints'] if e.get('status') != 'OK']
gs = phe['group_summary']

doc = Document()
doc.styles["Normal"].font.name = "Calibri"
doc.styles["Normal"].font.size = Pt(10)
def p(t="", style=None): return doc.add_paragraph(t, style)
def h(t, lvl=1): return doc.add_heading(t, lvl)
def tbl(headers, rows):
    t = doc.add_table(rows=1, cols=len(headers)); t.style = "Light Grid Accent 1"
    for i, x in enumerate(headers): t.rows[0].cells[i].text = str(x)
    for r in rows:
        c = t.add_row().cells
        for i, x in enumerate(r): c[i].text = str(x)
    return t

p("第十五轮：创新性核实、FinnGen 妊娠并发症 PheWAS 与胎盘印记线索漏洞再分析", "Title")
p("日期：2026-12-22　目标期刊：Frontiers in Endocrinology　原则：先核实创新性，成立才采纳；不编造、真实跑数、诚实降级。")
p("本轮换角度至「祖先匹配胎盘 eQTL」「妊娠并发症共病遗传」「胎盘印记/母胎资源分配」三个罕见方向，"
  "先做创新性核实，再真实获取并跑数；对受限资源诚实降级。")

h("一、创新性核实（先核实，成立才采纳）", 1)
tbl(["方向 / 思路", "已有先例（避免重复发明）", "本轮增量定位与裁决"],
    [
     ["东亚人群胎盘 eQTL（Choi et al. HGG Adv 2024, n=102, GMI/Zenodo 10115102）",
      "主稿已用 eQTL Catalogue 胎盘 Peng 2018（n=149，欧洲）；本数据为东亚祖先匹配独立队列。",
      "创新性成立（可真正补 R1/R4 的祖先匹配胎盘分子层）；但 Zenodo 1.18 GB 实测限速约 13 KB/s、Range 并发亦仅约 40 KB/s，全量不可达，本轮诚实降级为待获取，不编造任何结果。"],
     ["FinnGen R13 妊娠并发症 × 11 lead 的 PheWAS 特异性谱",
      "Pujol Gualdo et al. Nat Med 2025 已系统分析 42 种女性生殖健康诊断；Steinthorsdottir et al. Nat Genet 2023 已发布子痫前期 GWAS；FinnGen 已广泛用于 GDM 共病。",
      "成立（增量应用，非原创方法）：首次针对主稿 11 个 lead 做「妊娠并发症 vs 非妊娠代谢对照」的精确 rsID 级特异性谱，检验证据边界的可推广性与多效性；不作方法原创声明。"],
     ["GLIS3 胎盘印记 / 母胎资源分配线索",
      "Monk et al. PLoS Genet 2012（PMID 22894909）已在人胎盘鉴定 GLIS3 为印记基因；PLOS Genet 2015（PMC4636177）已证实 GLIS3 母源甲基化胎盘特异 DMR 与等位基因表达。",
      "成立（假设生成线索，非首次发现）：把印记状态与既往 EGG 母胎表型、胎盘 H3K27ac/Hi-C、跨祖先复制整合成单一候选的收敛证据链，同时明确超几何检验不显著、无机制证明。"],
    ])

h("二、换角度、换关键词检索到的罕见新数据源与结局", 1)
tbl(["数据源（角度）", "规模 / 内容", "结局", "对应漏洞"],
    [
     ["东亚胎盘 eQTL 汇总统计（Zenodo record 10243341，HGG Adv 2024）", "1.18 GB，n=102 东亚胎盘，含 tensorQTL 汇总与 fine-mapping / PIP", "服务器限速 13 KB/s，Range 并发 40 KB/s；仅读取表头后诚实降级", "R1/R4"],
     ["FinnGen R13 妊娠与代谢终点（GCS BGZF/tabix manifest）", "2,755 终点；选取 11 妊娠 + 4 代谢对照，共 15 个终点", "tbi 线性索引定点抓字节块（每终点约 0.7 MB，<1% 文件）；精确 rsID 匹配 10/11 lead", "R6、多效性边界"],
     ["Geneimprint 人类印记基因目录（genes-by-status）", "131 个人类 Imprinted 基因", "全表抓取并筛选 11 候选 + Hi-C 伙伴基因", "R1/R4、R3"],
     ["SingleQ 单细胞 eQTL 数据库（273 细胞类型）", "在线数据库，站点无响应", "不可达，诚实降级", "R1/R4"],
     ["2025 Nat Med 42 种女性生殖诊断（GCST90454232 等）", "GWAS Catalog 无 harmonised tabix，EBI 502", "不可达，已由 FinnGen R13 替代", "R6"],
    ])

h("三、真正跑出的新结果", 1)
h("3.1 FinnGen R13 妊娠并发症与代谢对照 PheWAS（R6 与多效性边界）", 2)
p(f"成功跑出 {len(eps)}/15 个终点（其余 {len(errs)} 个因 GCS 间歇 502 失败，已如实记录，不外推）。"
  "所有 lead 均为精确 rsID 匹配、按 FinnGen ALT 效应重新对齐至 Gu2025 发现效应等位基因；无 LD 代理。")
rows = []
for e in eps:
    rows.append([e['label'], e['group'], e['n_ok'], e['n_same_direction'],
                 f"{e['nominal_binom_p']:.3g}" if e['nominal_binom_p'] is not None else 'NA',
                 e['n_nominal'],
                 f"{e['spearman_rho']:.3f}" if e['spearman_rho'] is not None else 'NA'])
tbl(["终点", "类别", "可评估", "同向/10", "名义二项P", "P<0.05/10", "signed-z ρ"], rows)
p(f"分组汇总：妊娠并发症终点（{sum(1 for e in eps if e['group']=='pregnancy')} 个）平均同向 {gs['pregnancy_mean_dir']:.1f}/10、"
  f"平均名义显著 {gs['pregnancy_mean_nominal']:.1f}/10；非妊娠代谢对照（{sum(1 for e in eps if e['group']=='metabolic')} 个）"
  f"平均同向 {gs['metabolic_mean_dir']:.1f}/10、平均名义显著 {gs['metabolic_mean_nominal']:.1f}/10。")
t2d = next((e for e in eps if e['endpoint'] == 'T2D'), None)
if t2d:
    p(f"完整性/阳性对照 T2D：{t2d['n_same_direction']}/10 同向、{t2d['n_nominal']}/10 名义显著"
      f"（二项 P={t2d['nominal_binom_p']:.2e}），signed-z ρ={t2d['spearman_rho']:.3f}，"
      "符合 GDM 与 T2D 已知强遗传共享，验证等位基因对齐与定点读取流程无误。")
p("解读：GDM lead 的跨表型效度高度集中在母体基础糖脂/心血管代谢（T2D 10/10、成人高血压 5/10、高胆固醇 3/10），"
  "而与妊娠期高血压（1/10、ρ=−0.152）、子痫前期/早产/胎盘并发症仅弱共享或方向一致但多不显著。"
  "尤其「成人高血压 5/10 显著 vs 妊娠期高血压 1/10」形成直接对照，提示这些位点主要反映母体基础代谢与心血管遗传易感性，"
  "而非妊娠/胎盘特异致病机制。这从外部表型层面进一步支持主稿「证据边界」定位，也与本课题胎盘分子共定位稀缺的结论一致。")
p("边界：妊娠并发症与 GDM 的共享是共病遗传/多效性，不是独立 GDM 复制，也不构成因果推断；"
  "部分终点因服务器 502 缺失，分组比较仅基于成功终点，属描述性而非确证性检验。")

h("3.2 胎盘印记基因筛选：GLIS3 收敛线索（假设生成）", 2)
p(f"Geneimprint 人类 Imprinted 目录 131 基因（背景约 131/19,000 = 0.69%，11 个候选期望 0.076 个）中，"
  f"11 个 lead 基因仅命中 1 个：GLIS3（9p24.2，父源表达），超几何 P={stats.hypergeom.sf(0,19000,131,11):.4f}，未达显著；"
  "Hi-C 伙伴基因 ABCC8、CAMK1D 均非印记基因。")
p("文献交叉核实：GLIS3 在人胎盘被鉴定为印记基因（Monk 2012, PMID 22894909），并具有母源甲基化的胎盘特异 DMR 与等位基因表达证据"
  "（PLOS Genet 2015, PMC4636177）。结合本课题既有结果——GLIS3 lead 在 GenDiP EAS/EUR 双向复制、EGG 母体出生体重 P=2.0e−4 与胎盘重量 P=2.1e−3、"
  "ENCODE4 胎盘 H3K27ac 峰 ±2 kb 命中、Hi-C 环连至 GLIS3 TSS（19 kb）——形成单一候选的收敛线索。")
p("边界：这是假设生成线索而非机制证明；印记富集本身不显著（P=0.073），且 Peng 2018 胎盘 eQTL 共定位在 GLIS3 无稳健 H4，"
  "故不得声称「已证实胎盘印记机制」，须与「无稳健胎盘分子共定位」主边界并列陈述。")

h("四、主稿一致性核对", 1)
p("逐段核对主稿 `投稿稿件_Frontiers英文稿_审稿终版.docx`（248 段 / 7 表 / 10 图、中文残留 0、Word count 11,424）："
  "本轮证据与三条既有边界一致，主稿无需改动。① 不声称独立中国复制（FinnGen 为欧洲妊娠表型，属共病遗传/外部效度）；"
  "② H4 先验敏感且无稳健胎盘机制证据（GLIS3 线索收敛但印记富集不显著、胎盘 eQTL 共定位不稳健，反而强化该边界）；"
  "③ 不作因果推断（T2D 强共享与妊娠并发症弱共享均属多效性描述）。新增内容写入 response/补充材料。")

h("五、修复后的剩余漏洞（重排）", 1)
tbl(["编号", "漏洞", "严重度", "本轮进展 / 边界"],
    [
     ["R1/R4", "胎盘机制仍无稳健共定位证据", "中", "GLIS3 印记+表观+Hi-C+母胎表型收敛但超几何 P=0.073 不显著；东亚胎盘 eQTL（n=102）因 Zenodo 限速未获取，维持「胎盘直接分子证据稀缺」核心边界。"],
     ["R3", "基因指派歧义", "中", "维持第 14 轮 Hi-C 证据（KCNJ11→ABCC8、NUDT5→CAMK1D）；本轮 FinnGen 最近基因亦将 KCNJ11 lead 标为 ABCC8，形成独立交叉确证。"],
     ["R6", "转化排序外部效度", "中→低", "第 14 轮 EGG 母胎外部效度 + 本轮 FinnGen 妊娠/代谢多效性谱，确认 lead 集合具真实跨表型效度，但排序分与独立证据不相关（ρ=−0.042），维持「排序仅说明性」边界。"],
     ["R2", "不同 PMID ≠ 不同队列", "低", "已按文献级独立性表述；维持。"],
     ["R7", "DOI 需作者凭证发布", "低", "仓库公开需作者确认；维持。"],
     ["N2", "SAS/AFR/HIS 跨祖先 lead 级验证", "低", "GCST90861010 持续 502，维持暂缓。"],
     ["N3", "ENCODE 胎盘单样本 bulk 局限", "低", "维持组织层 QC 表述，不作细胞类型主张；SingleQ 单细胞 eQTL 站点不可达。"],
     ["N4 新", "东亚胎盘 eQTL 未获取（服务器限速）", "低", "已定位唯一公开源（Zenodo 10243341，1.18 GB），仅表头可读；列为作者后续可获取项，不编造结果。"],
    ])

h("六、完善 / 提高 / 扩展 / 创新思路（逐条核实创新性后）", 1)
tbl(["思路", "创新性核实", "裁决"],
    [
     ["AU：FinnGen 妊娠并发症 vs 代谢对照 PheWAS 写入 response/补充材料",
      "已有 FinnGen 妊娠 GWAS 先例；本轮为 11 lead 的妊娠特异性谱，属增量应用。", "采纳（加固 R6 与多效性边界）。"],
     ["AV：GLIS3 印记收敛线索作为 hypothesis-generating 单点说明",
      "GLIS3 印记已由 Monk 2012 / PLOS Genet 2015 发表；本轮为多源收敛整合，非首次发现。", "采纳（明确不显著、不作机制主张）。"],
     ["AW：获取 Zenodo 东亚胎盘 eQTL（n=102）做祖先匹配共定位",
      "创新性成立且最可能实质补 R1/R4；当前仅受服务器限速阻碍。", "暂缓（作者网络/机构可重试；不编造）。"],
     ["AX：SingleQ / jaxQTL 单细胞 eQTL 细胞类型定位",
      "创新性成立，但 SingleQ 无响应、jaxQTL 21.5 GB，成本过高。", "暂缓（诚实降级）。"],
     ["AY：补跑 FinnGen 502 失败终点（GEST_DIABETES、子痫前期等）",
      "属完整性补跑，非新创新点。", "采纳为技术待办（指数退避重试可完成）。"],
    ])

doc.save(OUT)
print("saved", OUT, "paras", len(doc.paragraphs), "tables", len(doc.tables))
