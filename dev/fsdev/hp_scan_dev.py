# dev only: homopolymer-anchored frame-switch scan (idea for a draft-assembly mode)
import sys, re, importlib.util, numpy as np
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
spec = importlib.util.spec_from_file_location('gf', '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'); gf = importlib.util.module_from_spec(spec); spec.loader.exec_module(gf)
W = 120
def scan(S, sites):
    L = len(S); R = gf.revcomp(S); AF, AR = gf.arr(S), gf.arr(R)
    kept, LC, LN, _ = gf.selftrain(S, R, AF, AR, gf.STOPS['11'], 300, 600)
    best = np.full(len(sites), -1e9)
    for strand, Aq in ((1, AF), (-1, AR)):
        n = len(Aq); prev = np.roll(Aq, 1); T = np.zeros((3, n + 1))
        for f in range(3):
            kk = (np.arange(n) - f) % 3; t = LC[kk, prev, Aq] - LN[prev, Aq]; t[0] = 0; T[f, 1:] = np.cumsum(t)
        c = sites if strand == 1 else L - sites
        ok = (c - W >= 0) & (c + W <= n); cc = np.clip(c, W, n - W)
        bef = np.stack([T[f][cc] - T[f][cc - W] for f in range(3)]); aft = np.stack([T[f][cc + W] - T[f][cc] for f in range(3)])
        fa = bef.argmax(0); fb = aft.argmax(0); i = np.arange(len(cc))
        d = (aft[fb, i] - aft[fa, i]) + (bef[fa, i] - bef[fb, i])
        d = np.where((fa != fb) & ok & (bef[fa, i] > 0) & (aft[fb, i] > 0), d, -1e9)
        best = np.maximum(best, d)
    return best
gb, seed = sys.argv[1], int(sys.argv[2])
head, feat, seq = M.split_gb(open(gb).read())
for e in (0.0, 1e-4, 1e-3):
    mseq, newidx, indels = M.mutate(seq, e, np.random.default_rng(seed))
    hp = np.array([m.start() for m in re.finditer(r'(A{3,}|C{3,}|G{3,}|T{3,})', mseq)])
    rnd = np.random.default_rng(1).integers(W, len(mseq) - W, len(hp))   # background: random positions
    s_hp = scan(mseq, hp); s_bg = scan(mseq, rnd)
    truth = np.array(sorted(p for p, _ in indels))
    for q in (99.9, 99.99):
        thr = np.percentile(s_bg[s_bg > -1e8], q) if (s_bg > -1e8).any() else 0
        calls = hp[s_hp > thr]
        if len(truth) and len(calls):
            prec = np.mean([np.min(np.abs(truth - p)) <= 10 for p in calls]); rec = np.mean([np.min(np.abs(calls - t)) <= 10 for t in truth])
        else: prec = rec = float('nan')
        print('e %g bg_q %.2f thr %.1f homopolymer sites %d calls %d (per Mb %.0f) precision %.2f recall %.3f indels %d' % (e, q, thr, len(hp), len(calls), len(calls) / len(mseq) * 1e6, prec, rec, len(truth)))
