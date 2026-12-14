# dev: choose which homopolymer to edit by the coding score of the edited window (best single frame, both strands)
import sys, re, io, contextlib, importlib.util, numpy as np
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
s = importlib.util.spec_from_file_location('g', '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'); g = importlib.util.module_from_spec(s); s.loader.exec_module(g)
gb, W, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]); HW = int(sys.argv[4]) if len(sys.argv) > 4 else 120
head, feat, seq = M.split_gb(open(gb).read()); mseq, newidx, indels = M.mutate(seq, 1e-3, np.random.default_rng(seed))
tp = np.array(sorted(n for n, o in indels))
R = g.revcomp(mseq); AF, AR = g.arr(mseq), g.arr(R)
with contextlib.redirect_stdout(io.StringIO()): kept, LC, LN, _ = g.selftrain(mseq, R, AF, AR, g.STOPS['11'], 300, 600)
STOP = {'TAA', 'TAG', 'TGA'}
def best_frame_score(w):
    best = -1e9
    for x in (w, g.revcomp(w)):
        a = g.arr(x); prev = np.roll(a, 1); n = len(a)
        for f in range(3):
            # disallow in-frame stops: a corrected gene should read through
            if any(x[i:i + 3] in STOP for i in range(f, n - 2, 3)): continue
            kk = (np.arange(n) - f) % 3; sc = float((LC[kk, prev, a] - LN[prev, a])[1:].sum())
            best = max(best, sc)
    return best
runs = [(m.start(), m.end()) for m in re.finditer(r'(A{3,}|C{3,}|G{3,}|T{3,})', mseq)]; st = np.array([a for a, b in runs])
hit = {'current': 0, 'score': 0}; n = 0
for l in open('%s/m_s%d_draft_frameshifts.txt' % (W, seed)):
    if l.startswith('#'): continue
    pos, sd, sh, hp, lab = l.rstrip('\n').split('\t'); q = int(pos) - 1
    j = int(np.argmin(np.abs(tp - q))); t = int(tp[j])
    if abs(t - q) > 30: continue
    n += 1
    k = int(np.searchsorted(st, q + 3, side='right')) - 1
    cur = runs[k] if k >= 0 and runs[k][0] - 3 <= q <= runs[k][1] + 3 else None
    hit['current'] += bool(cur and cur[0] - 1 <= t <= cur[1] + 1)
    lo = int(np.searchsorted(st, q - 45)); hi = int(np.searchsorted(st, q + 25, side='right'))
    cands = [r for r in runs[lo:hi] if r[0] - 25 <= q <= r[1] + 25]
    a0, b0 = max(0, q - HW), min(len(mseq), q + HW); bestsc, bestr = -1e18, None
    for r in cands:
        a = r[0]; w = mseq[a0:a] + (mseq[a] if lab == 'missing base' else '') + mseq[a + (1 if lab == 'extra base' else 0):b0]
        sc = best_frame_score(w)
        if sc > bestsc: bestsc, bestr = sc, r
    hit['score'] += bool(bestr and bestr[0] - 1 <= t <= bestr[1] + 1)
    if n >= 600: break
print(W.split('/')[-1], 'matched (first 600)', n, {k: round(v / n, 3) for k, v in hit.items()}, flush=True)
