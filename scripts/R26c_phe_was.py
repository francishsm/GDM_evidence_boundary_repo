#!/usr/bin/env python3
"""R26c: 四性状 (FG/1hG/2hG/HbA1c) lead 级 PheWAS 汇总, 等位补齐对齐至 GDM 发现等位."""
import json, math

R = '/workspace/GDM_evidence_boundary_repo/results'
r12 = json.load(open(f'{R}/R12_gendip_replication.json'))
gu = {l['rsid']: l['discovery'] for l in r12['leads']}
COMP = {'A':'T','T':'A','C':'G','G':'C'}

EAF_REF = {  # GDM 侧 EAF (EA 口径), R12
    'rs10758593': 0.409, 'rs2233580': 0.0659, 'rs35859536': 0.4253, 'rs4148646': 0.3929,
    'rs10466351': 0.4311, 'rs10487796': 0.3553, 'rs9348441': 0.4088, 'rs2882298': 0.6647,
    'rs6113722': 0.1432, 'rs10795945': 0.5649, 'rs149336329': 0.0484}
AMBIG = {rs for rs, eaf in EAF_REF.items() if abs(1 - eaf - eaf) < 0.5}  # 占位, 实际歧义集下硬编码
AMBIGUOUS = {'rs4148646', 'rs10487796', 'rs9348441'}  # A/T 或 C/G 型
EAF_TRAIT = json.load(open(f'{R}/R26_ambiguous_eaf.json'))

def align(ea_trait, oa_trait, ea_gdm, oa_gdm):
    """返回 sign 使 trait beta (trait EA 口径) 转到 GDM EA 口径; None=无法判定."""
    if ea_trait == ea_gdm or COMP.get(ea_trait) == ea_gdm:
        return +1  # trait 的 EA 即 GDM EA (原等位或补齐等位)
    if ea_trait == oa_gdm or COMP.get(ea_trait) == oa_gdm:
        return -1  # trait 的 EA 即 GDM OA (原等位或补齐等位)
    if oa_trait and (oa_trait == ea_gdm or COMP.get(oa_trait) == ea_gdm):
        return -1  # trait 的 OA 才是 GDM EA (EA/OA 报告互换)
    return None

def align_full(rs, h, ea_gdm, oa_gdm, label):
    """统一入口: 非歧义型用等位补齐; 歧义型 (A/T, C/G) 用 EAF 最近匹配仲裁链向."""
    ea_t = h['effect_allele']
    if rs not in AMBIGUOUS:
        return align(ea_t, h.get('other_allele', ''), ea_gdm, oa_gdm)
    # EAF 仲裁: trait EAF 对 [EAF_ref, 1-EAF_ref] 哪个更近 -> trait EA 是否 GDM EA
    eaf_src = EAF_TRAIT.get(label, {}).get(rs, {}).get('EAF')
    if eaf_src is None:
        return None
    try:
        eaf_t = float(eaf_src)
    except ValueError:
        return None
    eaf_ref = EAF_REF[rs]
    d_ea = abs(eaf_t - eaf_ref)
    d_oa = abs(eaf_t - (1 - eaf_ref))
    return +1 if d_ea <= d_oa else -1

def load(fn, label):
    try:
        return json.load(open(f'{R}/{fn}')), label
    except FileNotFoundError:
        return {}, label

TRAITS = [('R26_glycemic_FG_leads.json', 'FG'),
          ('R26_glycemic_1hG_leads.json', '1hG'),
          ('R26_glycemic_2hG_leads.json', '2hG'),
          ('R26_glycemic_HbA1c_leads.json', 'HbA1c')]
OURS = ['rs10758593','rs2233580','rs35859536','rs4148646','rs10466351','rs10487796',
        'rs9348441','rs2882298','rs6113722','rs10795945','rs149336329']

summary = {'note': 'Direction semantics: sign of trait beta aligned to the GDM discovery effect allele; concordant means the GDM risk/effect allele raises the glycemic trait level (same direction as GDM susceptibility). Overall beta column is #NA in all deposited files (MR-MEGA pipeline); per-ancestry beta_0..3 are unlabeled (4 columns for 5 ancestries) and small-ancestry columns are unstable (|beta|>1 recorded but flagged); direction uses the two largest-ancestry columns beta_0/beta_1.',
           'traits': {}}

for fn, label in TRAITS:
    hits, lab = load(fn, label)
    per = {}
    for rs in OURS:
        h = hits.get(rs)
        if not h:
            per[rs] = {'status': 'absent'}
            continue
        ea_gdm = gu[rs]['ea']
        ea_t, oa_t = h['effect_allele'], h.get('other_allele', '')
        sign = align_full(rs, h, ea_gdm, gu[rs]['oa'], label)
        if sign is None:
            per[rs] = {'status': 'allele-unresolvable', 'EA_trait': ea_t, 'EA_gdm': ea_gdm}
            continue
        try:
            p = float(h['p_value'])
        except (ValueError, KeyError):
            p = None
        bs = []
        for k in range(4):
            v = h.get(f'beta_{k}', '')
            try:
                b = float(v)
                if abs(b) > 1.0:  # 小祖先发散值, 记录但不计入方向
                    bs.append((k, b, 'unstable'))
                else:
                    bs.append((k, b * sign, 'ok'))
            except (ValueError, TypeError):
                pass
        stable = [b for _, b, f in bs if f == 'ok']
        n_con = sum(1 for b in stable if (b > 0) == (gu[rs]['beta'] > 0))
        per[rs] = {'EA_trait': ea_t, 'EA_gdm': ea_gdm, 'align_sign': sign,
                   'p_assoc': p, 'n': h.get('n'),
                   'het_P': float(h['P-value_ancestry_het']) if h.get('P-value_ancestry_het') not in ('', None) else None,
                   'beta_0..3_aligned': [b for _, b, f in bs],
                   'flags': [f for _, b, f in bs if f == 'unstable'],
                   'n_stable_anc': len(stable), 'n_concordant': n_con,
                   'beta_gdm': gu[rs]['beta']}
    summary['traits'][label] = per

# 汇总表
print('%-12s %6s | %10s %6s | %10s %6s | %10s %6s | %10s %6s' %
      ('lead','beta_gdm','FG_p','FG_dir','1hG_p','1hG_dir','2hG_p','2hG_dir','HbA1c_p','HbA1c_dir'))
for rs in OURS:
    row = [rs, gu[rs]['beta']]
    for _, lab in TRAITS:
        e = summary['traits'][lab].get(rs, {})
        if e.get('status'):
            row += ['-', '-']
        else:
            conc = f"{e['n_concordant']}/{e['n_stable_anc']}"
            row += [f"{e['p_assoc']:.3g}" if e['p_assoc'] else '-', conc]
    print('%-12s %6.4f | %10s %6s | %10s %6s | %10s %6s | %10s %6s' % tuple(row))

json.dump(summary, open(f'{R}/R26_glycemic_phewas_summary.json', 'w'), indent=1)
print('saved R26_glycemic_phewas_summary.json')
