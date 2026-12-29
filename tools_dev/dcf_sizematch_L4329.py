#!/usr/bin/env python3
"""DCF L4329 frozen harness: is the ChIA-PET-reference KPORE excess explained by loop COUNT? Gary NOMEREMORTAL Mason. MIT.
Not for medical use. Uses dcf_anchor.py functions unchanged, in-process.
Per map: Lp = loops with both anchors on the T-cell CTCF-peak reference; Lc = same for the ChIA-PET reference;
excess(Lp), excess(Lc) with 10,000 matched sets; 100 random subsets of Lp of size |Lc| (seeded), each scored with
10,000 matched sets; percentile = share of draws with excess < excess(Lc). Also the all-loops KPORE test.
Usage: python3 -I dcf_sizematch_L4329.py GTF REF_PEAKS.bedpe.gz REF_CHIAPET.bedpe.gz MUSCLE1 MUSCLE2 NONMUSCLE1 NONMUSCLE2
(the two references are the 4dn-format files written by dcf_newcell_L4321.sh / L4317.sh, identical construction)"""
import sys, os, re, random, numpy as np
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path.insert(0, D); import dcf_anchor as A
SETS, DRAWS, SEED = 10000, 100, 4329
def main():
    GTF, PK, CP = sys.argv[1:4]; maps = sys.argv[4:]
    GS = os.path.join(D, 'genesets')
    G = A.gene_table(GTF); names = [g[3] for g in G]; zl, zd = A.covariates(G)
    want = {l.strip() for l in open(os.path.join(GS, 'M3_KPORE.txt')) if l.strip()}
    excl = re.compile(open(os.path.join(GS, 'M3_pool_exclude.regex')).read().strip())
    members = np.array([i for i, n in enumerate(names) if n in want])
    pool = np.array([i for i, n in enumerate(names) if n not in want and not excl.match(n)])
    print('genes', len(members))
    ovp, ovc = A.ref_overlap([PK]), A.ref_overlap([CP])
    def test(loops, seed):
        H = A.hits(G, A.anchors_of(loops)).astype(float)
        return A.matched_test(H, members, pool, zl, zd, SETS, seed, 50)
    rng = random.Random(SEED)
    for m in maps:
        L = A.read_loops(m, 'all')
        Lp = [x for x in L if ovp(*x[:3]) and ovp(*x[3:])]; Lc = [x for x in L if ovc(*x[:3]) and ovc(*x[3:])]
        print('######## MAP', m)
        print('QC loops %d peaks-kept %d chiapet-kept %d shared %d' % (len(L), len(Lp), len(Lc), len(set(Lp) & set(Lc))))
        if len(L) < 20000 or len(Lp) < 2000 or len(Lc) < 2000 or len(Lc) > len(Lp):
            print('VOID-QC'); continue
        rp, rc, ra = test(Lp, SEED), test(Lc, SEED), test(L, SEED)
        draws = [test(rng.sample(Lp, len(Lc)), SEED + k + 1)['excess'] for k in range(DRAWS)]
        print('EX peaks %+.5f p_upper %.4f' % (rp['excess'], rp['p_upper']))
        print('EX chiapet %+.5f p_upper %.4f' % (rc['excess'], rc['p_upper']))
        print('EX all %+.5f p_lower %.4f' % (ra['excess'], ra['p_lower']))
        print('DRAWS mean %+.5f sd %.5f min %+.5f max %+.5f' % (np.mean(draws), np.std(draws), min(draws), max(draws)))
        print('PERCENTILE %.3f' % (sum(d < rc['excess'] for d in draws) / DRAWS))
    print('END')
if __name__ == '__main__':
    main()
