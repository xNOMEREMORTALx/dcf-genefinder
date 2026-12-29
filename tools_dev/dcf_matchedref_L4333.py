#!/usr/bin/env python3
"""DCF L4333 frozen harness: colon tissue Hi-C scored against a COLON-matched CTCF reference (Caco-2 ChIA-PET) and the
T-cell references. Gary NOMEREMORTAL Mason. MIT. Not for medical use. dcf_anchor.py functions unchanged, in-process.
Usage: python3 -I dcf_matchedref_L4333.py GTF TCELL_REF_PEAKS.bedpe.gz TCELL_REF_CHIAPET.bedpe.gz
         CACO2_PEAKS.bed.gz CACO2_LOOPS.bedpe.gz WORKDIR MAP [MAP2]"""
import sys, os, re, gzip, numpy as np
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path.insert(0, D); import dcf_anchor as A
SETS, SEED = 10000, 4333
def to4dn_from_bed(src, dst):
    o = gzip.open(dst, 'wt'); n = 0
    for l in gzip.open(src, 'rt'):
        f = l.split('\t')
        if len(f) >= 3 and f[1].isdigit(): o.write('\t'.join([f[0], f[1], f[2], f[0], f[1], f[2], 'CTCF-ChIAPET']) + '\n'); n += 1
    o.close(); return n
def to4dn_from_loops(src, dst):
    o = gzip.open(dst, 'wt'); L = A.read_loops(src, 'top')
    for c1, s1, e1, c2, s2, e2 in L:
        for c, s, e in ((c1, s1, e1), (c2, s2, e2)): o.write('\t'.join(map(str, [c, s, e, c, s, e, 'CTCF-ChIAPET'])) + '\n')
    o.close(); return len(L)
def main():
    GTF, TP, TC, CP, CL, W = sys.argv[1:7]; maps = sys.argv[7:]
    os.makedirs(W, exist_ok=True)
    print('colon peaks rows', to4dn_from_bed(CP, os.path.join(W, 'col_peaks.bedpe.gz')))
    print('colon chiapet loops used', to4dn_from_loops(CL, os.path.join(W, 'col_chiapet.bedpe.gz')))
    GS = os.path.join(D, 'genesets')
    G = A.gene_table(GTF); names = [g[3] for g in G]; zl, zd = A.covariates(G)
    want = {l.strip() for l in open(os.path.join(GS, 'M3_KPORE.txt')) if l.strip()}
    excl = re.compile(open(os.path.join(GS, 'M3_pool_exclude.regex')).read().strip())
    members = np.array([i for i, n in enumerate(names) if n in want])
    pool = np.array([i for i, n in enumerate(names) if n not in want and not excl.match(n)])
    print('genes', len(members))
    refs = [('tpeaks', TP), ('tchiapet', TC), ('cpeaks', os.path.join(W, 'col_peaks.bedpe.gz')), ('cchiapet', os.path.join(W, 'col_chiapet.bedpe.gz'))]
    OV = {k: A.ref_overlap([p]) for k, p in refs}
    def test(loops):
        H = A.hits(G, A.anchors_of(loops)).astype(float)
        return A.matched_test(H, members, pool, zl, zd, SETS, SEED, 50)
    for m in maps:
        L = A.read_loops(m, 'all'); print('######## MAP', m)
        kept = {k: [x for x in L if OV[k](*x[:3]) and OV[k](*x[3:])] for k, _ in refs}
        print('QC loops %d ' % len(L) + ' '.join('%s-kept %d' % (k, len(v)) for k, v in kept.items()))
        if len(L) < 20000 or any(len(v) < 2000 for v in kept.values()):
            print('VOID-QC'); continue
        for k, _ in refs:
            r = test(kept[k]); print('EX %s %+.5f p_upper %.4f' % (k, r['excess'], r['p_upper']))
        r = test(L); print('EX all %+.5f p_lower %.4f' % (r['excess'], r['p_lower']))
    print('END')
if __name__ == '__main__':
    main()
