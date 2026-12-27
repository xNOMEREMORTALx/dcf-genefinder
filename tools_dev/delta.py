"""Delta extractor: the per-base gap between the best and second-best frame score, which is what a frame-switch
penalty is recouped against. DCF E79. Gary NOMEREMORTAL Mason."""
import sys, os, re, json
sys.path.insert(0, '/home/claude/dcf-genefinder')
import numpy as np
import dcf_genefinder_mobile as G
def delta_for(path):
    rid, F, feats = G.read_genbank(path)
    L = len(F); R = G.revcomp(F); AF, AR = G.arr(F), G.arr(R)
    kept, LC, LN, _ = G.selftrain(F, R, AF, AR, G.STOPS['11'], 300, 600)
    out = {}
    gaps = []
    for strand, Sq, Aq in ((1, F, AF), (-1, R, AR)):
        n = len(Aq); prev = np.roll(Aq, 1); t = np.zeros((3, n))
        for f in range(3):
            kk = (np.arange(n) - f) % 3
            t[f] = LC[kk, prev, Aq] - LN[prev, Aq]
        t[:, 0] = 0
        s = np.sort(t, axis=0)          # ascending: s[2]=best, s[1]=second
        gaps.append(s[2] - s[1])
    g = np.concatenate(gaps)
    out['delta_median'] = float(np.median(g))
    out['delta_mean'] = float(np.mean(g))
    out['delta_p75'] = float(np.percentile(g, 75))
    out['recoup_hp_bases'] = float(6.0 / out['delta_median']) if out['delta_median'] > 0 else None
    out['recoup_other_bases'] = float(16.0 / out['delta_median']) if out['delta_median'] > 0 else None
    out['bp'] = L
    out['gc'] = float((F.count('G') + F.count('C')) / L)
    return out
if __name__ == '__main__':
    res = {}
    for p in sys.argv[2:]:
        tag = os.path.basename(p).replace('.gb', '')
        res[tag] = delta_for(p)
        print(tag, json.dumps(res[tag]), flush=True)
    json.dump(res, open(sys.argv[1], 'w'), indent=1)
