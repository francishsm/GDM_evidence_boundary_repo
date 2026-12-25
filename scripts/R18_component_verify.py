"""R18: Assemble Non_T2D_GDM.txt.gz from chunk parts and run exact-rsID nominal
verification of component classification (VE / N5 fix).

Targets:
  A. 11 Gu2025 East Asian GDM lead variants -> nominal beta/se/p in the
     discovery T2D-independent (Non_T2D) component (FinnGen-based).
  B. Table S1 replication-stage T2D-independent component GWS independent SNPs
     (sanity: rs10466351 must appear GWS; other S1 rsIDs are NOT in the
     discovery file unless shared).
  C. Table S5 T2D-dependent component leads overlapping our lead loci ->
     their nominal stats in the T2D-independent component (expect non-GWS).

Honest boundary: discovery component stats are FinnGen (European); our leads
are East Asian variants shared across ancestries. Verification is of the
classification logic, not an East Asian replication.
"""
import os, json, gzip, hashlib, subprocess, sys

ART = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r16'
REPO = '/workspace/GDM_evidence_boundary_repo'
GZ = os.path.join(ART, 'Non_T2D_GDM.txt.gz')
PARTS = GZ + '.parts'

SZ = 308815948
CHUNK = 4 * 1024 * 1024
n_expected = (SZ + CHUNK - 1) // CHUNK

# ---- 1. assemble ----
parts = sorted(os.listdir(PARTS))
have = [p for p in parts if p.endswith('.part')]
if len(have) < n_expected:
    print(f'INCOMPLETE: {len(have)}/{n_expected} parts'); sys.exit(2)
with open(GZ, 'wb') as out:
    for i in range(n_expected):
        p = os.path.join(PARTS, f'{i}.part')
        with open(p, 'rb') as f:
            out.write(f.read())
size = os.path.getsize(GZ)
print('assembled', size, 'expected', SZ, 'OK' if size == SZ else 'SIZE-MISMATCH')

# md5 check
md5 = hashlib.md5()
with open(GZ, 'rb') as f:
    for buf in iter(lambda: f.read(1 << 20), b''):
        md5.update(buf)
print('md5', md5.hexdigest())

# ---- 2. targets ----
leads = json.load(open(os.path.join(REPO, 'results/R12_gendip_replication.json')))['leads']
lead_rs = {l['rsid']: l['gene'] for l in leads}

import openpyxl
wb = openpyxl.load_workbook(os.path.join(ART, 'MOESM1.xlsx'), read_only=True)
s1 = {}
for r in wb['Table S1'].iter_rows(min_row=2, values_only=True):
    if r[0]: s1[str(r[0])] = dict(locus=r[1], pos37=r[4], beta=r[8], se=r[9], p=r[10])
s5 = {}
for r in wb['Table S5'].iter_rows(min_row=3, values_only=True):
    if r[0]: s5[str(r[0])] = dict(pos37=r[5], beta=r[9], se=r[10], p=r[11])

targets = set(lead_rs) | set(s1) | set(s5)
print('targets', len(targets))

# ---- 3. stream match (header-aware) ----
res = {}
with gzip.open(GZ, 'rt') as f:
    header = f.readline().rstrip('\n').split('\t')
    print('header', header[:20])
    ci = {name: i for i, name in enumerate(header)}
    # typical plink2/FinnGen cols: #chrom chrom rs pos_ref pos_alt allele1 allele2 af ... beta se p
    def col(*names):
        for n in names:
            if n in ci: return ci[n]
        return None
    c_rs = col('#rsid', 'rsid', 'SNP', 'rs', 'ID', 'rs_number')
    c_beta = col('beta', 'BETA', 'est', 'beta_1', 'effect')
    c_se = col('sebeta', 'se', 'SE', 'se_1', 'stderr')
    c_p = col('pval', 'p', 'P', 'Pval_Estimate', 'p_value', 'Pval')
    c_ea = col('allele1', 'A1', 'alt', 'ea')
    c_oa = col('allele2', 'A2', 'ref', 'oa')
    c_af = col('af_alt', 'af_alt_cases', 'af', 'MAF', 'freq')
    assert c_rs is not None and c_p is not None, 'missing key columns'
    for line in f:
        p = line.rstrip('\n').split('\t')
        rs = p[c_rs]
        if rs in targets and rs not in res:
            res[rs] = dict(
                beta=float(p[c_beta]) if c_beta is not None else None,
                se=float(p[c_se]) if c_se is not None and p[c_se] else None,
                pval=float(p[c_p]) if p[c_p] else None,
                ea=p[c_ea] if c_ea is not None else None,
                oa=p[c_oa] if c_oa is not None else None,
                af=p[c_af] if c_af is not None else None)
            if len(res) == len(targets):
                break
print('matched', len(res), '/', len(targets))

out = dict(
    source='Zhou S, Ran Z, Li Y et al., Genome Med 2026 (PMID 42174728), Zenodo record 19532939 file Non_T2D_GDM.txt.gz (discovery-stage T2D-independent GDM component, FinnGen inputs), assembled from 74 ranged chunks',
    md5_assembled=md5.hexdigest(),
    n_targets=len(targets), n_matched=len(res),
    leads_nominal={rs: dict(gene=lead_rs[rs], **res[rs]) for rs in lead_rs if rs in res},
    leads_not_matched=sorted(set(lead_rs) - set(res)),
    s1_replication_component=[dict(rs=rs, paper=s1[rs], component_file=res.get(rs)) for rs in s1 if rs in res],
    s5_t2d_dependent_in_independent_component=[dict(rs=rs, paper=s5[rs], component_file=res.get(rs)) for rs in s5 if rs in res],
)
json.dump(out, open(os.path.join(REPO, 'results/R18_component_nominal_verify.json'), 'w'), indent=1)
print('saved R18_component_nominal_verify.json')
for rs, v in out['leads_nominal'].items():
    print(f"  {v['gene']:8s} {rs:12s} beta={v['beta']} p={v['pval']}")
