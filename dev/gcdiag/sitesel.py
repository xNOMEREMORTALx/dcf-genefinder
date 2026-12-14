import sys, re, numpy as np
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
gb, W, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
head, feat, seq = M.split_gb(open(gb).read()); mseq, newidx, indels = M.mutate(seq, 1e-3, np.random.default_rng(seed))
tp = np.array(sorted(n for n, o in indels))
runs = [(m.start(), m.end()) for m in re.finditer(r'(A{3,}|C{3,}|G{3,}|T{3,})', mseq)]; st = np.array([a for a, b in runs])
def cur(q):
    k = int(np.searchsorted(st, q + 3, side='right')) - 1
    return runs[k] if k >= 0 and runs[k][0] - 3 <= q <= runs[k][1] + 3 else None
def longest(q, w):
    lo = int(np.searchsorted(st, q - w - 20)); hi = int(np.searchsorted(st, q + w, side='right'))
    c = [r for r in runs[lo:hi] if r[0] - w <= q <= r[1] + w]
    return max(c, key=lambda r: (r[1] - r[0], -abs((r[0] + r[1]) / 2 - q))) if c else None
res = {'current': 0, 'longest10': 0, 'longest15': 0, 'longest20': 0}; n = 0
for l in open('%s/m_s%d_draft_frameshifts.txt' % (W, seed)):
    if l.startswith('#'): continue
    q = int(l.split('\t')[0]) - 1; j = int(np.argmin(np.abs(tp - q))); t = int(tp[j])
    if abs(t - q) > 30: continue
    n += 1
    for k, r in (('current', cur(q)), ('longest10', longest(q, 10)), ('longest15', longest(q, 15)), ('longest20', longest(q, 20))):
        res[k] += bool(r and r[0] - 1 <= t <= r[1] + 1)
print(W.split('/')[-1], 'matched', n, {k: round(v / n, 3) for k, v in res.items()})
