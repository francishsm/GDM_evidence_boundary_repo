# -*- coding: utf-8 -*-
"""第十一轮 R2/R3：Gu2025发现队列 × Liu2026独立中国GDM全量sumstats
1) lead级固定效应meta + Cochran Q/I² 异质性
2) 区域 ±100kb GWAS-GWAS coloc.abf (p12=1e-5,1e-6) —— 位点级/变异级独立复制
把第十轮的"方向级复制"升级为"位点级共享因果变异"证据。"""
import gzip, json, math, os
from scipy.stats import chi2

D = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
GU = f'{D}/GCST90566419_full.tsv.gz'
LIU = f'{D}/GCST90837243_full.tsv.gz'

f5 = json.load(open(f'{D}/fix5_independent_china_results.json'))
leads = {}
for r in f5['rows']:
    if r['status']=='OK':
        leads[r['gene']] = {'rsid':r['rsid'],'chr':str(r['chr']),'pos':int(r['pos']),
                            'disc_beta':r['discovery_beta'],'ref':r['discovery_ref']}

# 区域窗口 ±150kb（容纳GRCh37/38差异）
regions = {g:(v['chr'], v['pos']-150000, v['pos']+150000) for g,v in leads.items()}

def scan(path, cols_rs='rs_id'):
    """逐行扫描gzip，仅保留落在任一区域的SNP"""
    want = {}
    for g,(c,a,b) in regions.items():
        want.setdefault(c,[]).append((a,b,g))
    keep = {}
    with gzip.open(path,'rt') as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
        ix = {h:i for i,h in enumerate(hdr)}
        for line in fh:
            p = line.rstrip('\n').split('\t')
            c = p[ix['chromosome']]
            if c not in want: continue
            try: pos = int(p[ix['base_pair_location']])
            except: continue
            hit = None
            for a,b,g in want[c]:
                if a <= pos <= b: hit=g; break
            if hit is None: continue
            rs = p[ix[cols_rs]] if cols_rs in ix else p[ix['SNP']]
            try:
                beta=float(p[ix['beta']]); se=float(p[ix['standard_error']])
                eaf=float(p[ix['effect_allele_frequency']]); pv=float(p[ix['p_value']])
            except: continue
            keep.setdefault(hit,{})[rs] = {
                'beta':beta,'se':se,'var':se*se,'eaf':eaf,'p':pv,
                'ea':p[ix['effect_allele']],'oa':p[ix['other_allele']],'pos':pos}
    return keep

print('scanning Gu2025...',flush=True)
gu = scan(GU, 'rs_id')
print('scanning Liu2026...',flush=True)
liu = scan(LIU, 'SNP')

def coloc_abf(b1,v1,b2,v2,p1=1e-4,p2=1e-4,p12=1e-5):
    """标准coloc.abf近似(Wallace 2014)：单因果ABF，返回H3/H4"""
    def logabf(b, v):
        v = max(v,1e-12)
        r = 0.04**2
        V = v + r
        return 0.5*(math.log(v/V) + (b*b)*(1/v - 1/V))
    la1 = [logabf(b,v) for b,v in zip(b1,v1)]
    la2 = [logabf(b,v) for b,v in zip(b2,v2)]
    def lse(xs):
        m=max(xs); return m+math.log(sum(math.exp(x-m) for x in xs))
    # 单因果：H0=1, H1=sum(ABF1), H2=sum(ABF2),
    # H3=sum(ABF1)*sum(ABF2) (两个独立因果), H4=sum(ABF1*ABF2) (共享因果)
    L0 = 0.0
    L1 = math.log(p1/(1-p1)) + lse(la1)
    L2 = math.log(p2/(1-p2)) + lse(la2)
    L3 = math.log(p1*p2*(1-p12)/((1-p1)*(1-p2))) + lse(la1) + lse(la2)
    L4 = math.log(p1*p2*p12/((1-p1)*(1-p2))) + lse([x+y for x,y in zip(la1,la2)])
    L=[L0,L1,L2,L3,L4]; m=max(L); tot=sum(math.exp(x-m) for x in L)
    return math.exp(L[3]-m)/tot, math.exp(L[4]-m)/tot

rows=[]
for g,info in leads.items():
    A = gu.get(g,{}); B = liu.get(g,{})
    common = sorted(set(A)&set(B))
    # lead meta
    rs = info['rsid']
    a = A.get(rs); b = B.get(rs)
    meta = None
    if a and b:
        # 对齐到Gu的effect_allele
        sgn = 1.0 if b['ea']==a['ea'] else -1.0 if b['ea']==a['oa'] else None
        if sgn is not None:
            b2 = sgn*b['beta']; v2=b['var']
            w1=1/a['var']; w2=1/v2
            bm=(w1*a['beta']+w2*b2)/(w1+w2); vm=1/(w1+w2)
            Q=w1*(a['beta']-bm)**2 + w2*(b2-bm)**2
            pQ=chi2.sf(Q,1); I2=max(0.0,(Q-1)/Q)*100
            meta={'beta_meta':round(bm,5),'se_meta':round(math.sqrt(vm),5),
                  'Q':round(Q,3),'p_Q':round(pQ,4),'I2_pct':round(I2,1)}
    # 区域 GWAS-GWAS coloc（按rsID对齐到Gu的effect_allele），导出TSV供R coloc精确计算
    b1=[];v1=[];b2=[];v2=[];eafs=[]
    nflip=0
    for r in common:
        a=A[r]; b=B[r]
        sgn = 1.0 if b['ea']==a['ea'] else -1.0 if b['ea']==a['oa'] else None
        if sgn is None: continue
        b1.append(a['beta']); v1.append(a['var'])
        b2.append(sgn*b['beta']); v2.append(b['var'])
        eafs.append(a['eaf'])
        if sgn<0: nflip+=1
    with open(f'{D}/R11_gwascolloc_{g}.tsv','w') as f:
        f.write('beta1\tvar1\tbeta2\tvar2\teaf\n')
        for x1,y1,x2,y2,e in zip(b1,v1,b2,v2,eafs):
            f.write(f'{x1}\t{y1}\t{x2}\t{y2}\t{e}\n')
    h3_5=h4_5=h3_6=h4_6=None
    if len(b1)>=20:
        h3_5,h4_5=coloc_abf(b1,v1,b2,v2,p12=1e-5)
        h3_6,h4_6=coloc_abf(b1,v1,b2,v2,p12=1e-6)
    rows.append({'gene':g,'rsid':rs,'n_gu':len(A),'n_liu':len(B),'n_common':len(common),
                 'n_aligned':len(b1),'n_flip':nflip,'meta':meta,
                 'H4_p12e5':round(h4_5,4) if h4_5 is not None else None,
                 'H4_p12e6':round(h4_6,4) if h4_6 is not None else None,
                 'H3_p12e5':round(h3_5,4) if h3_5 is not None else None})
    print(f"{g:9s} common={len(common):4d} aligned={len(b1):4d} flip={nflip:4d} "
          f"H4(1e-5)={h4_5 if h4_5 is None else round(h4_5,4)} "
          f"H4(1e-6)={h4_6 if h4_6 is None else round(h4_6,4)} "
          f"meta={meta}",flush=True)

n_h4_08_5 = sum(1 for r in rows if r['H4_p12e5'] is not None and r['H4_p12e5']>=0.8)
n_h4_08_6 = sum(1 for r in rows if r['H4_p12e6'] is not None and r['H4_p12e6']>=0.8)
res={'数据源':('Gu2025 GCST90566419 (12,024 cases/67,845 controls) × '
              'Liu2026 GCST90837243 (11,670 cases/65,896 controls + 38,827 replication) 两个完全独立中国GDM GWAS'),
     '窗口':'每lead ±150kb，按rsID与effect_allele对齐',
     '方法':'lead级固定效应IVW meta + Cochran Q/I²；区域单因果coloc.abf (p12=1e-5,1e-6)',
     'n_loci':len(rows),'n_H4_ge08_p12e5':n_h4_08_5,'n_H4_ge08_p12e6':n_h4_08_6,'rows':rows,
     '边界':('GWAS-GWAS共定位检验两个队列是否共享因果变异，不使用分子QTL，'
             '故不能单独指派因果基因；lead为标签SNP；coloc.abf为单因果近似，'
             '多因果情形应以coloc-SuSiE为准。')}
json.dump(res,open(f'{D}/R11_gwas_gwas_coloc.json','w'),ensure_ascii=False,indent=1)
print('DONE H4>=0.8:', n_h4_08_5, '(1e-5)', n_h4_08_6, '(1e-6)',flush=True)
