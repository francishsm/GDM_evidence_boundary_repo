# -*- coding: utf-8 -*-
import json, math, os
from docx import Document
from docx.shared import Pt, RGBColor
from scipy import stats

D = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r14"
OUT = "/workspace/第十四轮_创新性核实_ENCODE胎盘表观与EGG母胎外部效度_漏洞再分析报告.docx"
chrom = json.load(open(f"{D}/R14_encode_chromatin.json"))
sym = json.load(open(f"{D}/R14_ensg_symbols.json"))
egg = json.load(open(f"{D}/R14_egg_cross_trait.json"))
rank = json.load(open("/workspace/GDM_evidence_boundary_repo/results/drug_priority_results.json"))["ranking"]
rank_map = {r["gene"]: r for r in rank}

doc = Document()
st = doc.styles["Normal"]; st.font.name = "Calibri"; st.font.size = Pt(10)

def p(t="", style=None):
    return doc.add_paragraph(t, style)
def h(t, lvl=1):
    return doc.add_heading(t, lvl)
def tbl(headers, rows, widths=None):
    t = doc.add_table(rows=1, cols=len(headers)); t.style = "Light Grid Accent 1"
    for i, x in enumerate(headers): t.rows[0].cells[i].text = str(x)
    for r in rows:
        c = t.add_row().cells
        for i, x in enumerate(r): c[i].text = str(x)
    return t

p("第十四轮：创新性核实、ENCODE4 胎盘表观/Hi-C 与 EGG 母胎外部效度漏洞再分析", "Title")
p("日期：2026-12-22　目标期刊：Frontiers in Endocrinology　原则：先核实创新性，成立才采纳；不编造、真实跑数、诚实降级。")
p("说明：本轮沿用「换角度、换关键词、找罕见数据源」策略，先对上一轮暂缓方向及本轮新方向做创新性核实，"
  "再引入两类此前完全未用的公开资源——ENCODE4 人胎盘表观基因组/三维基因组与 EGG 联盟母胎表型 GWAS——"
  "真实下载并跑数，针对 R1/R3/R4/R6 做实证修复与边界重排。")

h("一、创新性核实（先核实，成立才采纳）", 1)
p("核实对象为本轮拟采纳的两个数据层，以及上一轮暂缓的两条思路。逐条比对已有文献后裁决如下：")
tbl(["方向 / 思路", "已有先例（避免重复发明）", "本轮增量定位与裁决"],
    [
     ["ENCODE4 胎盘 H3K27ac/H3K4me3/CTCF/Hi-C 分层与 lead 靶基因重指派",
      "Elliott et al. Nat Genet 2024 已用 chromatin interactions 注释 FinnGen GDM 13 位点（Supp Table 11）；Owen et al. Biol Reprod 2023 已发布胎盘增强子图谱。",
      "成立（增量应用，非原创方法）：首次在本证据边界框架内系统检验 11 个 lead 的胎盘活性染色质与三维靶基因指派，直接量化「最近基因指派」的非唯一性；引用先例，不宣称方法原创。"],
     ["EGG 母体出生体重/胎盘重量作为 GDM lead 的外部效度检验",
      "Beaumont et al. HMG 2018 / Warrington et al. Nat Genet 2019 已证实母体血糖位点（MTNR1B、GCK、TCF7L2 等）影响子代出生体重与母胎效应分离。",
      "成立（增量应用，非首次发现）：针对主稿 11 lead 集合与转化排序做独立表型效度校准，并给出「排序分与独立母胎证据不相关」的负面结果；不声称首次发现母胎共享。"],
     ["AS：跨祖先 SAS/AFR/HIS GDM meta（GCST90861010，906 MB）",
      "GenDiP 2026 原始论文已报告多祖先结果。",
      "维持暂缓：EBI 非 tabix 大文件持续 502，lead 级核对不可达（诚实降级，N2 保留）。"],
     ["AT：胎盘单细胞计数/开放染色质从头分析",
      "ENCODE4 已发布 released 人胎盘 snATAC-seq（ENCSR029KFQ/207ABL）与 snRNA-seq（ENCSR021QIA/789PLK），但仅提供 8–19 GB fastq/BAM，无 peak/count matrix。",
      "维持暂缓：无现成矩阵、需从头比对与 peak calling，性价比低；本轮以 ENCODE4 胎盘 ChIP-seq + Hi-C 峰层作为替代性调控证据。"],
    ])

h("二、换角度、换关键词检索到的罕见新数据源与结局", 1)
p("检索关键词从「GDM GWAS / mQTL / eQTL」切换到「human placenta intact Hi-C / ENCODE4 placenta histone ChIP / "
  "EGG maternal offspring birth weight / placental weight GWAS / snATAC-seq」。结局如下：")
tbl(["数据源（角度）", "规模 / 内容", "结局", "对应漏洞"],
    [
     ["ENCODE4 人胎盘 intact Hi-C（ENCSR395DZW / ENCFF546NNX，GRCh38）", "15,987 条显著染色质环（bedpe，870 KB）", "全部下载并跑通 lead 锚点与靶基因注释", "R3、R1/R4"],
     ["ENCODE4 人胎盘 ChIP-seq（H3K27ac×2、H3K4me3×2、H3K27me3、H3K36me3、CTCF×2）", "8 个峰集，合计约 28 万峰（bed.gz，0.3–2 MB/个）", "7 个 bed 峰集成功（H3K27ac_2 为 bigBed 未纳入），跑通 ±2 kb 状态谱", "R1/R4、R3"],
     ["EGG 母体子代出生体重 GWAS（Beaumont 2018 / NG2019，GRCh37）", "Maternal_BW_European_meta，337 MB，n≈198k–210k", "全量下载并跑通 10/11 lead（PAX4 未收录）", "R6"],
     ["EGG 母体胎盘重量 GWAS（2023，pw_maternal_sex_gest，GRCh37）", "589 MB，n≈9k–13.6k", "全量下载并跑通 10/11 lead", "R6、R1/R4"],
     ["ENCODE4 人胎盘 snATAC-seq / snRNA-seq", "fastq/BAM 8–19 GB，无现成矩阵", "暂缓（诚实降级）", "R1/R4"],
     ["GenDiP 跨祖先 SAS/AFR/HIS meta（GCST90861010）", "906 MB，非 tabix", "EBI 持续 502，暂缓（N2 保留）", "N2"],
    ])

h("三、真正跑出的新结果", 1)
h("3.1 ENCODE4 胎盘活性染色质状态谱（R1/R4）", 2)
act_rows = []
for r in chrom["leads"]:
    m = r["marks"]
    hits = [k.replace("_1", "").replace("_2", "") for k in ["H3K27ac_1", "H3K4me3_1", "H3K4me3_2"]
            if m.get(k) and m[k]["dist"] <= 2000]
    ds = [m[k]["dist"] for k in ["H3K27ac_1", "H3K4me3_1", "H3K4me3_2"] if m.get(k)]
    act_rows.append([r["gene"], r["rsid"], ",".join(hits) if hits else "无",
                     f"{min(ds)/1000:.1f} kb" if ds else "NA",
                     len(r["hic_loops_25kb"])])
tbl(["基因", "lead", "±2 kb 活性标记", "最近活性峰距离", "Hi-C 环(±25 kb)"], act_rows)
p("结论：仅 3/10 可评估 lead 在 ±2 kb 内直接落在胎盘活性启动子/增强子峰（GLIS3、MTNR1B 为 H3K27ac；MYO5C 为 H3K4me3），"
  "7/10 lead 的 Hi-C 锚点（±25 kb）存在显著胎盘染色质环。这与第 11 轮胎盘先验无关 BF4/BF3 7/7<1、第 12 轮 PLOS 胎盘 0/11、"
  "第 13 轮 GoDMC 全血 10/11 有 GWS cis-mQTL 共同构成「血液/体细胞层调控普遍、胎盘直接分子共定位稀缺」的证据边界。"
  "边界：peak 重叠与 Hi-C 环均不等于功能因果，且不证明胎盘机制。")

h("3.2 Hi-C 三维靶基因重指派：R3 基因指派歧义的直接实证", 2)
p("将可评估 lead 的 ±25 kb 区域与 15,987 条胎盘 Hi-C 环锚点相交，并用 Ensembl REST 注释环路另一端最近的蛋白编码基因 TSS：")
tbl(["Lead 位点", "Hi-C 伙伴 TSS", "距 TSS", "与最近基因指派比较"],
    [
     ["GLIS3 rs10758593", "GLIS3", "19 kb", "一致"],
     ["KCNJ11 rs4148646", "ABCC8", "0.6 kb", "不一致（KCNJ11 自身 TSS 88 kb）"],
     ["MTNR1B rs10466351", "MTNR1B", "98 kb", "一致"],
     ["DGKB rs10487796", "DGKB", "260 kb", "一致"],
     ["NUDT5 rs10795945", "CAMK1D", "308 kb", "不一致（远端长程环）"],
     ["FOXA2 rs6113722", "（±100 kb 无蛋白编码启动子）", "-", "无注释"],
    ])
p("关键发现：KCNJ11 lead 的胎盘 Hi-C 环锚点距 ABCC8 TSS 仅 606 bp（ABCC8 与 KCNJ11 共同编码 KATP 通道），"
  "而距 KCNJ11 自身 TSS 88 kb；NUDT5 lead 连到 308 kb 外的 CAMK1D。这是对 R3「最近基因指派歧义」的独立三维证据。"
  "边界：Hi-C 环仅覆盖 6/10 lead，且染色质接触不等于增强子-启动子功能连接，故不改写主稿基因名，仅作为指派非唯一性的边界说明。")

h("3.3 EGG 独立母胎表型外部效度（R6）", 2)
bw = egg["datasets"]["EGG_maternal_birthweight_2019"]["summary"]
pw = egg["datasets"]["EGG_maternal_placental_weight_2023"]["summary"]
p(f"母体子代出生体重（2019）：{bw['n_ok']}/11 lead 可评估，{bw['n_same_direction']}/{bw['n_ok']} 同方向（二项 P={bw['direction_binom_p']:.3f}），"
  f"{bw['n_nominal']}/{bw['n_ok']} 名义显著（P<0.05，二项 P={bw['nominal_binom_p']:.2e}），signed z 秩相关 ρ={bw['spearman_rho']:.3f}（P={bw['spearman_p']:.3f}）。"
  f"母体胎盘重量（2023）：{pw['n_ok']}/11 可评估，{pw['n_same_direction']}/{pw['n_ok']} 同方向（P={pw['direction_binom_p']:.3f}），"
  f"{pw['n_nominal']}/{pw['n_ok']} 名义显著（P={pw['nominal_binom_p']:.2e}），ρ={pw['spearman_rho']:.3f}（P={pw['spearman_p']:.4f}）。")
bwr = {r["gene"]: r for r in egg["datasets"]["EGG_maternal_birthweight_2019"]["rows"]}
pwr = {r["gene"]: r for r in egg["datasets"]["EGG_maternal_placental_weight_2023"]["rows"]}
genes = [g for g in bwr if bwr[g]["status"] == "OK" and pwr[g]["status"] == "OK"]
frows = []
for g in genes:
    p1, p2 = bwr[g]["egg_p"], pwr[g]["egg_p"]
    fp = stats.chi2.sf(-2 * (math.log(max(p1, 1e-300)) + math.log(max(p2, 1e-300))), 4)
    frows.append([g, f"{p1:.3g}", f"{p2:.3g}", f"{fp:.3g}",
                  "是" if bwr[g]["same_direction"] else "否", "是" if pwr[g]["same_direction"] else "否",
                  f"{rank_map[g]['score']:.3f}"])
tbl(["基因", "BW P", "胎盘重量 P", "联合 Fisher P", "BW 同向", "PW 同向", "转化排序分"], frows)
k = sum(float(r[3]) < 0.05 for r in frows)
p(f"联合检验：{k}/{len(genes)} lead 的 Fisher 组合 P<0.05（二项 P={stats.binomtest(k, len(genes), 0.05, alternative='greater').pvalue:.2e}），"
  "说明主稿 11 lead 集合在完全独立的母胎表型中显著富集，R6 外部效度获得实质缓解。")
p("边界：EGG 与 Gu2025 队列独立，但母体血糖遗传效应与出生体重/胎盘重量存在已知生物学共享（尤其 MTNR1B、GLIS3），"
  "故这是「外部表型效度」而非「独立 GDM 复制」；不作因果推断；胎盘重量样本量较小（n≈9k–13.6k），效能有限。")

h("3.4 负面结果：转化排序分与独立母胎证据不相关（重要边界校准）", 2)
fp = [stats.chi2.sf(-2 * (math.log(max(bwr[g]["egg_p"], 1e-300)) + math.log(max(pwr[g]["egg_p"], 1e-300))), 4) for g in genes]
rho, pr = stats.spearmanr([rank_map[g]["score"] for g in genes], [-math.log10(max(x, 1e-300)) for x in fp])
top4 = [r["gene"] for r in sorted(rank, key=lambda x: -x["score"])[:4]]
p(f"转化排序分与独立母胎联合证据的 Spearman ρ={rho:.3f}（P={pr:.3f}）。排序 top4 为 {', '.join(top4)}："
  "其中 MTNR1B（联合 P=5.0e−19）与 CDKAL1（P=0.033）有母胎关联，但 SLC30A8（P=0.303）与 KCNJ11（P=0.069）无显著关联。"
  "这直接说明：现有「说明性转化排序」不能解释为母胎功能优先级或临床转化优先级；该负面结果应写入 response/补充材料，"
  "进一步巩固主稿「排序仅作提示、不作因果或用药建议」的边界（R6 的关键限定）。")

h("四、主稿一致性核对", 1)
p("逐段核对 `投稿稿件_Frontiers英文稿_审稿终版.docx`（248 段 / 7 表 / 10 图、中文残留 0、首页 Word count: 11,424）："
  "本轮所有新证据均与三条既有边界一致，主稿无需改动。具体而言：① 不声称独立中国复制（EGG 为欧洲母胎表型，非 GDM 复制）；"
  "② H4 先验敏感且无稳健胎盘机制证据（ENCODE 胎盘活性峰与 Hi-C 仅覆盖少数 lead，且不等于功能连接，反而强化该边界）；"
  "③ 不作因果推断（排序与母胎证据不相关进一步排除优先级解读）。新增数据写入 response 与补充材料，不扩张主稿声明。")

h("五、修复后的剩余漏洞（重排）", 1)
tbl(["编号", "漏洞", "严重度", "本轮进展 / 边界"],
    [
     ["R1/R4", "胎盘机制仍无稳健共定位证据", "中", "ENCODE4 胎盘活性峰 3/10、Hi-C 环 7/10 覆盖但非功能连接；与 R11/R12/R13 合并为「胎盘直接分子证据稀缺」的明确边界，不再视为可修复缺口，转为课题核心结论之一。"],
     ["R3", "基因指派歧义", "中", "Hi-C 给出 KCNJ11→ABCC8（0.6 kb）、NUDT5→CAMK1D（308 kb）直接实证；维持「最近基因非唯一」声明，不改写主稿基因名。"],
     ["R6", "转化排序外部效度", "中→低", "EGG 双表型证明 lead 集合外部效度（5/10 联合 P<0.05，二项 P=6.4e−5），但排序分与母胎证据 ρ=−0.042（P=0.907）→ 排序仅说明性，外部效度问题以诚实边界收敛。"],
     ["R2", "不同 PMID ≠ 不同队列", "低", "已按文献级独立性表述；维持。"],
     ["R7", "DOI 需作者凭证发布", "低", "仓库公开需作者确认；维持。"],
     ["N2", "SAS/AFR/HIS 跨祖先 lead 级验证", "低", "GCST90861010（906 MB）EBI 持续 502，维持暂缓与降级。"],
     ["N3 新", "ENCODE 胎盘峰与 Hi-C 的单样本/无细胞类型分辨局限", "低", "ENCODE4 胎盘 Hi-C 与 ChIP 来自单个胎盘样本且为 bulk 组织，无法区分滋养层/基质/免疫细胞；表述为「胎盘组织层 QC」，不作细胞类型特异性主张。"],
    ])

h("六、完善 / 提高 / 扩展 / 创新思路（逐条核实创新性后）", 1)
tbl(["思路", "创新性核实", "裁决"],
    [
     ["AU：把「转化排序与独立母胎证据不相关」写入 response/补充材料作为排序边界的实证校准",
      "属诚实边界强化，非原创方法；现有文献未对本类排序做母胎表型负面对照。", "采纳（高价值，直接加固 R6）。"],
     ["AV：Hi-C 靶基因重指派（KCNJ11/ABCC8、NUDT5/CAMK1D）作为 R3 直接证据",
      "Elliott 2024 已用染色质交互注释 GDM 位点；本轮为增量应用，不作方法原创。", "采纳（写入 response/补充材料，不改写主稿）。"],
     ["AW：EGG 母体出生体重/胎盘重量外部效度层",
      "Beaumont 2018 / Warrington 2019 已有母胎共享先例；本轮为 lead 集合与排序的独立效度检验。", "采纳（写入 response/补充材料）。"],
     ["AX：ENCODE4 胎盘 snATAC-seq / snRNA-seq 从头 peak calling 与细胞类型分辨",
      "创新性成立（可真正补 R1/R4 细胞类型层），但仅 8–19 GB fastq/BAM，需重计算。", "暂缓（成本/收益比低，诚实降级）。"],
     ["AY：扩大 Hi-C/增强子-启动子链接覆盖（如Capture-C / 胎盘特异 enhancer 图谱）",
      "创新性成立，但当前公开胎盘 Hi-C 仅 15,987 环、覆盖 6/10 lead，属覆盖不足。", "暂缓，列为后续湿实验/合作方向。"],
     ["AZ：多祖先 SAS/AFR/HIS GDM lead 级验证",
      "创新性成立，但 EBI 大文件持续 502。", "暂缓（N2 保留）。"],
    ])

doc.save(OUT)
print("saved", OUT, "paras", len(doc.paragraphs), "tables", len(doc.tables))
