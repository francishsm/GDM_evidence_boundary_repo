#!/usr/bin/env python3
"""Build 1000G LD matrix for the 259 islet-aligned MYO5C SNPs (incl. lead)."""
import pandas as pd, pyliftover, pysam, numpy as np, time, pickle, os
BASE = "/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc"
CHAIN = "/tmp/hg38ToHg19.over.chain.gz"
VCF = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr15.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"

al = pd.read_csv(f"{BASE}/islet_aligned/van_de_Bunt_islet_MYO5C.tsv", sep="\t")
lo = pyliftover.LiftOver(CHAIN)
# rsid -> (chr,pos38,ref,alt) ; use qtl alleles as handedness
pos38 = {}
for _, r in al.iterrows():
    pos38[r['rsid']] = (int(r['chrom']), int(r['pos']), r['qtl_ref'], r['qtl_alt'])
pos37 = {}
for rs,(c,p,ref,alt) in pos38.items():
    h = lo.convert_coordinate('chr'+str(c), p)
    if h: pos37[rs] = (int(h[0][1]), ref, alt)
center = int(np.median([v[0] for v in pos37.values()]))

def fetch():
    g={}
    for att in range(5):
        try:
            tb=pysam.TabixFile(VCF)
            for r in tb.fetch('15', center-300000, center+300000):
                x=r.split('\t')
                gt=np.array([int(v.split('|')[0])+int(v.split('|')[1]) for v in x[9:]],dtype=float)
                g[(int(x[1]),frozenset([x[3],x[4]]))]=(x[3],x[4],gt)
            tb.close(); return g
        except Exception as e:
            if att==4: print('FETCH FAIL',repr(e)[:100],flush=True); return g
            time.sleep(4)
    return g

g1000=fetch()
snps,gts=[],[]
for _,r in al.iterrows():
    rs=r['rsid']
    if rs not in pos37: continue
    p,ref,alt=pos37[rs]
    key=(p,frozenset([ref,alt]))
    if key not in g1000: continue
    g_ref,g_alt,gt=g1000[key]
    gtx = gt if g_alt==alt else 2-gt   # orient to qtl_alt
    snps.append(rs); gts.append(gtx)
G=np.array(gts)
ld=np.nan_to_num(np.corrcoef(G))
mind=np.linalg.eigvalsh(ld).min()
if mind<1e-6: ld=ld+np.eye(len(snps))*(1e-4-mind)
out=dict(snps=snps,ld=ld,freq=G.mean(axis=0)/2,center=center,n1000=G.shape[1])
pickle.dump(out,open(f"{BASE}/ld_islet_MYO5C.pkl","wb"))
pd.DataFrame(ld,index=snps,columns=snps).to_csv(f"{BASE}/ld_islet_MYO5C.csv")
print('matched',len(snps),'/',len(al),'lead?', 'rs149336329' in snps,
      'n1000',G.shape[1],'mineig',round(float(mind),5),flush=True)
