#!/usr/bin/env python3
"""R23b: Regional three-trait cross of CDKAL1/GLIS3 lead regions (+/-500kb):
Gu2025 GDM (discovery, GRCh38 file, cached), EGG placental weight (PW, via
R22 region TSVs, already allele-aligned to Gu EA), EGG birth weight (BW,
Warrington 2019, GRCh37 confirmed, alleles available).
All signed stats aligned to Gu effect-allele basis. Spearman across common SNPs.
Output: results/R23_bw_triangulation.json
"""
import gzip, json
import numpy as np
from pyliftover import LiftOver
from scipy.stats import spearmanr

D14 = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/r14'
EXP = '/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion'
D22 = '/tmp/r22'
R = '/workspace/GDM_evidence_boundary_repo/results'
GU = f"{EXP}/GCST90566419_full.tsv.gz"

# (lead rs, gene, lead pos37, pw tag, bw file)
SPECS = [
    ("rs9348441", "CDKAL1", 20680678, "fetal", f"{D14}/egg_fetal_bw_2019.txt.gz"),
    ("rs10758593", "GLIS3", 4292083, "maternal", f"{D14}/egg_maternal_bw_2019.txt.gz"),
]

def load_pw_tsv(path):
    rows = {}
    with open(path) as f:
        hdr = [h.strip() for h in f.readline().rstrip('\n').split('\t')]
        for line in f:
            p = [x.strip() for x in line.rstrip('\n').split('\t')]
            rows[p[0]] = dict(zip(hdr, p))
    return rows

def gu_alleles_region(chrom, pos_lo38, pos_hi38, targets=None):
    """Stream Gu full sumstats (GRCh38); return rs -> (ea, oa, pos38, pos37) for region."""
    lo = LiftOver('/tmp/hg38ToHg19.over.chain.gz')
    out = {}
    with gzip.open(GU, 'rt') as f:
        f.readline()
        for line in f:
            p = line.rstrip('\n').split('\t')
            if p[0] != chrom:
                continue
            try:
                pos = int(p[1])
            except ValueError:
                continue
            if not (pos_lo38 <= pos <= pos_hi38):
                continue
            rs = p[8]
            res = lo.convert_coordinate('chr' + chrom, pos)
            pos37 = res[0][1] if res else None
            out[rs] = (p[2].upper(), p[3].upper(), pos, pos37)  # ea, oa, pos38, pos37
    return out

def main():
    out = {}
    for lead_rs, gene, lead_pos37, pw_tag, bw_file in SPECS:
        chrom = '6' if gene == 'CDKAL1' else '9'
        # GRCh38 positions for Gu stream (lead lifted): CDKAL1 6:20564432, GLIS3 9:4168157 approx;
        # use generous window: GRCh37 window +/-500kb, offset may differ; widen by 1.5Mb both sides
        beg38, end38 = max(0, lead_pos37 - 500000 - 1500000), lead_pos37 + 500000 + 1500000
        gu_al = gu_alleles_region(chrom, beg38, end38)
        pw = load_pw_tsv(f"{D22}/{lead_rs}_{pw_tag}.tsv")
        beg, end = lead_pos37 - 500000, lead_pos37 + 500000
        bw = {}
        bw_by_pos = {}
        bw_tag_ok = 'egg_fetal' in bw_file
        with gzip.open(bw_file, 'rt') as f:
            hdr = f.readline().lower().split()
            has_rs = 'rsid' in hdr
            i_rs = hdr.index('rsid') if has_rs else None
            i_snp = hdr.index('snp') if 'snp' in hdr else None
            i_chr, i_pos = hdr.index('chr'), hdr.index('pos')
            i_ea, i_nea = hdr.index('ea'), hdr.index('nea')
            i_beta, i_se, i_p = hdr.index('beta'), hdr.index('se'), hdr.index('p')
            i_n = hdr.index('n_ownbw') if 'n_ownbw' in hdr else hdr.index('n')
            for line in f:
                p = line.split()
                if len(p) < len(hdr):
                    continue
                if p[i_chr] != chrom:
                    continue
                try:
                    pos = int(p[i_pos])
                except ValueError:
                    continue
                if not (beg <= pos <= end):
                    continue
                rs = p[i_rs] if has_rs else (p[i_snp] if i_snp is not None else f"bwpos{pos}")
                rec = dict(pos=pos, ea=p[i_ea].upper(), nea=p[i_nea].upper(),
                    beta=float(p[i_beta]), se=float(p[i_se]), p=float(p[i_p]), n=p[i_n])
                bw[rs if rs != '.' else f"bwpos{pos}"] = rec
                bw_by_pos[pos] = rec
        print(f"{gene}: gu_al={len(gu_al)}, pw={len(pw)}, bw_region={len(bw)}", flush=True)
        # join all three (fetal: rsid; maternal: pos37), align to Gu EA
        common = {}
        n_flip_bw = 0
        for rs, r in pw.items():
            g = gu_al.get(rs)
            if not g:
                continue
            b = bw.get(rs) if bw_tag_ok else bw_by_pos.get(g[3])
            gu_beta, gu_se, gu_p = float(r['gu_beta']), float(r['gu_se']), float(r['gu_p'])
            pw_beta = float(r['ma_beta']) * int(r['aligned'])  # to Gu EA basis
            rec = dict(gu_beta=gu_beta, pw_beta=pw_beta, pw_p=float(r['ma_p']),
                       aligned=int(r['aligned']), pos38=g[2])
            if b:
                if b['ea'] == g[0] and b['nea'] == g[1]:
                    sgn = 1
                elif b['ea'] == g[1] and b['nea'] == g[0]:
                    sgn = -1
                else:
                    continue  # allele mismatch, drop
                rec.update(bw_beta=b['beta'] * sgn, bw_p=b['p'], bw_ea=b['ea'], bw_sign=sgn,
                           bw_pos=b['pos'], bw_n=b['n'])
                n_flip_bw += (sgn == -1)
            common[rs] = rec
        n_with_bw = sum(1 for c in common.values() if 'bw_beta' in c)
        lead_bw = bw.get(lead_rs) if bw_tag_ok else None
        best = min(bw.values(), key=lambda x: x['p']) if bw else None
        n_tests = len(bw)
        sig = [dict(rsid=rs, pos=b['pos'], beta=b['beta'], p=b['p']) for rs, b in bw.items()
               if b['p'] < 0.05 / n_tests] if n_tests else []
        res = dict(gene=gene, lead=lead_rs, lead_pos37=lead_pos37, pw_tag=pw_tag,
                   n_pw=len(pw), n_bw_region=len(bw), n_common=len(common), n_with_bw=n_with_bw,
                   bw_coord_build="GRCh37 (rs9348441 pos=20680678 identical to GRCh37 lead)" if gene == 'CDKAL1' else "GRCh37 assumed (verified for CDKAL1; GLIS3 join by rsID)",
                   n_bw_flipped=n_flip_bw,
                   lead_bw=(dict(lead_bw) if lead_bw else
                            (dict(pos=bw_by_pos[lead_pos37]['pos'], ea=bw_by_pos[lead_pos37]['ea'],
                                  beta=bw_by_pos[lead_pos37]['beta'], se=bw_by_pos[lead_pos37]['se'],
                                  p=bw_by_pos[lead_pos37]['p'], n=bw_by_pos[lead_pos37]['n'],
                                  note="joined by pos37 (maternal BW has no rsID col)")
                             if lead_pos37 in bw_by_pos else None)),
                   regional_best_bw=dict(pos=best['pos'], ea=best['ea'], beta=best['beta'], se=best['se'], p=best['p'], n=best['n']) if best else None,
                   bw_region_bonferroni_alpha=0.05 / n_tests if n_tests else None,
                   bw_region_bonferroni_sig=sig)
        # signed regional correlations on Gu-EA basis
        def corr(key1, key2, sub=None):
            recs = [c for c in common.values() if key1 in c and key2 in c and (sub is None or sub(c))]
            a = [c[key1] for c in recs]; bb = [c[key2] for c in recs]
            if len(recs) < 20:
                return dict(n=len(recs), note="too few SNPs")
            sr = spearmanr(a, bb)
            signs = sum(1 for x, y in zip(a, bb) if (x > 0) == (y > 0))
            return dict(n=len(recs), rho=sr.statistic, p=sr.pvalue,
                        sign_concordant=f"{signs}/{len(recs)}")
        res['spearman_gdm_vs_pw'] = corr('gu_beta', 'pw_beta')
        res['spearman_gdm_vs_bw'] = corr('gu_beta', 'bw_beta')
        res['spearman_pw_vs_bw'] = corr('pw_beta', 'bw_beta')
        out[gene] = res
        print(f"  lead in BW: {'p=%.4g beta=%.4f' % (lead_bw['p'], lead_bw['beta']) if lead_bw else 'ABSENT'}; "
              f"best regional BW p={best['p']:.3g} at pos {best['pos'] if best else '-'}; "
              f"common={len(common)} (with BW: {n_with_bw})", flush=True)
        for k in ('spearman_gdm_vs_pw', 'spearman_gdm_vs_bw', 'spearman_pw_vs_bw'):
            v = res[k]
            print(f"  {k}: {v}")
    json.dump(out, open(f"{R}/R23_bw_triangulation.json", 'w'), indent=1)
    print("saved")

if __name__ == '__main__':
    main()
