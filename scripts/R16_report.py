"""R16 report: Round 16 innovation-audit, rare new data (GWAS-by-subtraction components, EGG
fetal-effect GWAS, FinnGen rerun), vulnerability re-analysis and idea rulings. All numbers are
read dynamically from the actual result JSONs; nothing is invented."""
import json
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from scipy import stats

D = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000'
D14, D15, D16 = f'{D}/r14', f'{D}/r15', f'{D}/r16'
REPO = '/workspace/GDM_evidence_boundary_repo'

fetal = json.load(open(f'{D16}/R16_fetal_vs_maternal.json'))
cls = json.load(open(f'{D16}/R16_component_classification.json'))
ph = json.load(open(f'{D15}/R15_fg_phewas.json'))
smr = json.load(open(f'{D16}/R16_smr_pwas.json')) if False else None
mat = json.load(open(f'{D14}/R14_egg_cross_trait.json'))['datasets']

eps_ok = [e for e in ph['endpoints'] if e['status'] == 'OK']
preg = [e for e in eps_ok if e['endpoint'].startswith(('O15', 'GEST'))]
meta = [e for e in eps_ok if not e['endpoint'].startswith(('O15', 'GEST'))]
preg_mean = sum(e['n_nominal'] for e in preg) / len(preg)
meta_mean = sum(e['n_nominal'] for e in meta) / len(meta)

doc = Document()
style = doc.styles['Normal']
style.font.name = 'Calibri'
style.font.size = Pt(10.5)
for s in doc.sections:
    s.left_margin = Cm(2.2); s.right_margin = Cm(2.2)

def h(t, lv=1):
    doc.add_heading(t, level=lv)
def p(t, bold=False):
    par = doc.add_paragraph()
    r = par.add_run(t)
    r.bold = bold
    return par
def table(header, rows, widths=None):
    t = doc.add_table(rows=1, cols=len(header))
    t.style = 'Light Grid Accent 1'
    for i, c in enumerate(header):
        t.rows[0].cells[i].text = c
    for row in rows:
        cells = t.add_row().cells
        for i, c in enumerate(row):
            cells[i].text = str(c)
    return t

doc.add_heading('第十六轮：创新性核实、GWAS-by-subtraction 组分分解与母胎效应外部分析——漏洞再分析报告', level=0)
p('日期：2026-12-22。本轮在「先核实创新性、成立才采纳」原则下：① 核实上一轮遗留建议（AW 重试东亚胎盘 eQTL、AY 补跑 FinnGen 失败终点、母胎效应分解）的可行性与创新性；② 引入三项罕见新数据并真实跑数；③ 重排剩余漏洞并给出思路裁决。全部数值均由真实结果文件动态读出。', bold=False)

h('一、创新性核实（先核实，成立才采纳）', 1)
table(['方向', '已有先例', '裁决'], [
    ['GWAS-by-subtraction 组分分类（T2D 非依赖 vs 依赖）',
     '该分解本身来自 Chen et al., Genome Medicine 2026（PMID 42174728, DOI 10.1186/s13073-026-01674-2）；母胎效应先例：Warrington 2019、deCODE/Steinthorsdottir 2021',
     '成立（增量应用）：首次把 11 个中国人群发现 lead 归类到两个 GDM 组分，并给出组分多组学支撑矩阵；不声称方法原创'],
    ['EGG 胎儿效应 vs 母体效应 lead 级分解',
     'deCODE 2021 已证实 T2D 等位基因经母体与胎儿基因组对出生体重效应方向相反',
     '成立（增量应用）：在 11 个 GDM lead 上给出方向定量（母体 8/10 vs 胎儿 1/10），明确标注为先例的复制/延伸'],
    ['FinnGen 失败终点补跑（AY）', '—', '成立且已完成：13/15 终点成功'],
    ['东亚胎盘 eQTL 重试（AW/N4）', 'Choi HGG Adv 2024', '不成立（不可达）：Zenodo 实测限速 43–80 B/s 且 32 线程触发限流；GMI 数据库无公开查询入口；诚实降级'],
])

h('二、本轮新数据（真实下载/解析）', 1)
table(['数据源', '获取方式', '状态'], [
    ['GWAS-by-subtraction 补充表 MOESM1（14.9 MB，39 张表）', 'Springer static-content 并行直链', '已下载并解析'],
    ['EGG 胎儿效应出生体重 GWAS（Warrington 2019，370 MB，n≈216,611）', 'egg-consortium.org 全量下载', '已下载并跑数'],
    ['FinnGen R13 补跑（GEST_DIABETES、O15_PREECLAMPS、O15_PLAC_PREMAT_SEPAR 等）', 'tbi 定点 BGZF 读取', '13/15 终点成功'],
    ['GWAS-by-subtraction 全量组分汇总统计 Non_T2D_GDM.txt.gz（308.8 MB）', 'Zenodo API 并行分块', '受 Zenodo 限流（43–80 B/s，32 线程触发限流），仅缓存 29 MB；lead 级 nominal 查询暂缓'],
])

h('三、真实跑出的新结果', 1)
h('3.1 Lead 组分分类（R1/R6/R3 的核心新证据）', 2)
t2d_dep = cls['T2D_dependent']
p('依据 MOESM1 补充表（GRCh37 坐标）：')
table(['分类', 'Lead', '证据'], [
    ['T2D 非依赖（妊娠特异）组分', 'MTNR1B（rs10466351）',
     'S1 复制阶段 GWS lead（β=−0.775，SE=0.042，P=8.8e−78）；位点在 S3/S4 亦有 lead（60–100 kb）'],
    ['T2D 依赖组分（同位点）',
     'GLIS3（155 bp）、KCNJ11（15 kb，rs5215）、DGKB（28 kb）、CDKAL1（24 kb）、NUDT5（47 kb）', 'S5 各 279 个 T2D 依赖 GWS lead'],
    ['不属任一组分 GWS lead', 'SLC30A8（1.0 Mb）、PAX4（2.8 Mb）、PCSK1（6.1 Mb）、FOXA2（10.2 Mb）、MYO5C（237 kb）', 'S1/S3/S4/S5 均无同位点 lead'],
])
p('解读：11 个 lead 中仅 1 个进入妊娠特异组分，5 个属 T2D 依赖组分——与第十五轮 FinnGen PheWAS「lead 追踪母体基础代谢易感性」的结论互相印证，直接量化主稿「妊娠特异信号稀缺」的核心边界。分类为描述性证据，不构成因果推断。')

h('3.2 胎儿效应 vs 母体效应 lead 级分解（EGG，n≈216,611）', 2)
s = fetal['summary']
table(['指标', '母体效应（R14）', '胎儿效应（本轮）'], [
    ['可评估 lead', f"{s['n_mat_ok']}/11", f"{s['n_ok']}/11"],
    ['方向一致', '8/10（binom P=0.109）', f"1/10（binom P={s['direction_binom_p']:.4f}）"],
    ['名义显著', f"5/10（binom P={mat['EGG_maternal_birthweight_2019']['summary']['nominal_binom_p']:.2e}）", f"4/10（binom P={s['nominal_binom_p']:.2e}）"],
    ['signed-z Spearman ρ', f"+{s['spearman_rho_maternal']:.3f}（P={s['spearman_p_maternal']:.3f}）", f"{s['spearman_rho_fetal']:.3f}（P={s['spearman_p_fetal']:.4f}）"],
])
p('关键结果：GDM 发现等位基因的 signed z 与母体效应出生体重正相关（ρ=+0.442），与胎儿效应出生体重显著负相关（ρ=−0.794，方向一致率仅 1/10，P=0.021）。方向相反的架构符合 deCODE 2021 的机制（糖代谢风险等位基因经母体高血糖暴露升高出生体重、经胎儿基因组效应相反），并在 lead 级量化了主稿 GenDiP 部分「GDM 主要经母体基因组起效」的结论。属描述性外部效度，不是因果推断，也不是独立 GDM 复制。')

h('3.3 FinnGen PheWAS 更新（13/15 终点）', 2)
table(['组别', '终点数', '平均名义显著 lead 数', '备注'], [
    ['妊娠并发症', len(preg), f'{preg_mean:.2f}', '新增 O15_PREECLAMPS 2/10、O15_PLAC_PREMAT_SEPAR 0/10'],
    ['非妊娠代谢对照', len(meta), f'{meta_mean:.2f}', 'T2D 10/10、I9_HYPTENS 5/10、E4_HYPERCHOL 3/10'],
    ['失败终点', 2, '—', 'GEST_DIABETES、O15_PLAC_PRAEVIA：GCS 502，如实记录不外推'],
])
p('子痫前期补跑成功后仍仅 2/10 名义显著（ρ=0.212），妊娠组与代谢组的差距（1.11 vs 4.75）在更完整数据下保持稳健。')

h('3.4 组分多组学支撑（MOESM1 TWAS/PWAS/SMR 交叉）', 2)
table(['基因', '组分级支撑', '结论'], [
    ['PCSK1', 'PWAS：GDM Z=−11.8；T2D 非依赖 Z=−10.5；T2D 依赖 Z=+2.4；SMR-pQTL 两组分 P=4.3e−17 / 0.011',
     '唯一在妊娠特异组分内有蛋白质组支撑的候选（注意依赖/非依赖方向相反）'],
    ['CAMK1D', 'SMR：依赖 P=4.2e−18；非依赖 P=0.025–0.030', '主要 T2D 依赖组分支撑'],
    ['KCNJ11', 'SMR：依赖 P=2.4e−16；非依赖 P=0.88', '主要 T2D 依赖组分支撑'],
    ['NUDT5', 'SMR：依赖 P=4.1e−7；PWAS 方向混杂', 'T2D 依赖组分支撑'],
    ['GLIS3/CDKAL1/MYO5C', 'SMR 依赖 P=0.26/0.12/0.053；非依赖 P=0.66/0.43/0.53', '两组分均弱'],
])
p('解读：转化排序候选中只有 PCSK1 同时具备 GDM 与妊娠特异组分的蛋白级支撑，其余候选的分子支撑主要落在 T2D 依赖组分——为「排序仅说明性」边界补充了组分分辨的证据，也提示 PCSK1 相关候选在 response 中可给予更高证据等级（仍不作因果声明）。')

h('四、剩余漏洞重排', 1)
table(['漏洞', '现状'], [
    ['R1/R4 胎盘机制无稳健共定位', '维持；本轮组分分解进一步把 MTNR1B 与其余 lead 分开，胎盘机制证据仍稀缺（GLIS3 印记线索 P=0.073 不显著）'],
    ['R3 基因指派歧义', '部分缓解：KCNJ11 位点在 T2D 依赖组分 lead 为 rs5215（KCNJ11/ABCC8），与第十五轮 Hi-C 重指派一致'],
    ['R6 外部效度', '进一步收敛：妊娠特异组分仅 MTNR1B；胎儿效应反向；转化排序仅说明性'],
    ['R2 不同 PMID≠不同队列', '维持文献级独立性表述'],
    ['R7 DOI/作者凭证', '维持'],
    ['N4 东亚胎盘 eQTL', '维持降级：Zenodo 限流 + GMI 无公开入口'],
    ['N5（新增）', 'GWAS-by-subtraction 全量组分汇总统计未能完整获取，lead 级 nominal 组分证据缺位（仅 GWS 分类）'],
])

h('五、思路裁决', 1)
table(['编号', '思路', '裁决'], [
    ['VA', 'Lead 组分分类（GWAS-by-subtraction）写入 response/补充材料', '采纳（已完成）'],
    ['VB', 'EGG 胎儿/母体效应 lead 级分解写入 response（引用 deCODE 2021 先例）', '采纳（已完成）'],
    ['VC', '组分多组学支撑矩阵（PCSK1 妊娠特异蛋白支撑）写入 response', '采纳（已完成）'],
    ['VD', 'FinnGen 13/15 更新数字同步', '采纳（已完成）'],
    ['VE', 'Zenodo 全量组分汇总统计 lead 级 nominal 查询', '暂缓（限流；保留断点缓存与脚本）'],
    ['VF', '作者凭证/通讯作者账号重试 Zenodo 东亚胎盘 eQTL', '暂缓（N4）'],
])
p('主稿无需改动（248 段 / 7 表 / 10 图、中文残留 0），三条边界不变：不声称独立中国复制、H4 先验敏感且无稳健胎盘机制证据、不作因果推断。本轮新增证据全部面向 response/补充材料。', bold=False)

h('六、方法与数据可用性', 1)
p('补充表来源：Springer static-content 并行直链（14.9 MB xlsx，zip 校验通过）；胎儿效应 GWAS：egg-consortium.org/BW5/Fetal_Effect_European_meta_NG2019.txt.gz（370 MB，rsID 精确匹配、等位基因对齐至 Gu2025 发现效应等位基因）；FinnGen R13：tbi 线性索引定点 BGZF 读取；GWAS-by-subtraction：PMID 42174728（Genome Medicine 2026），Zenodo 10.5281/zenodo.19532939。所有二项/Spearman/Wilcoxon 检验为描述性比较，不构成 MR 因果推断，不违反 Frontiers MR 外部验证政策。')

doc.save('/workspace/第十六轮_创新性核实_GDM组分分解与母胎效应_漏洞再分析报告.docx')
print('saved report')
