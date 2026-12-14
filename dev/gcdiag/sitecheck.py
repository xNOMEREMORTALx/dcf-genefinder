import sys, re, numpy as np
from collections import Counter
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
gb, W, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
head, feat, seq = M.split_gb(open(gb).read()); mseq, newidx, indels = M.mutate(seq, 1e-3, np.random.default_rng(seed))
tp = np.array(sorted(n for n, o in indels))
runs = [(m.start(), m.end()) for m in re.finditer(r'(A{3,}|C{3,}|G{3,}|T{3,})', mseq)]; st = np.array([a for a, b in runs])
C = Counter(); D = []
for l in open('%s/m_s%d_draft_frameshifts.txt' % (W, seed)):
    if l.startswith('#'): continue
    pos, sd, sh, hp, lab = l.split('\t'); q = int(pos) - 1
    j = int(np.argmin(np.abs(tp - q))); d = int(tp[j]) - q
    if abs(d) > 30: continue
    D.append(d); k = int(np.searchsorted(st, q + 3, side='right')) - 1
    chosen = runs[k] if k >= 0 and runs[k][0] - 3 <= q <= runs[k][1] + 3 else None
    t = int(tp[j]); C['edit hits the true run' if chosen and chosen[0] - 1 <= t <= chosen[1] + 1 else ('no run chosen' if not chosen else 'edit at a different run')] += 1
print(dict(C)); D = np.array(D); print('switch minus truth offset: median %d, |d|<=3 %.2f, |d|<=10 %.2f' % (np.median(-D), np.mean(np.abs(D) <= 3), np.mean(np.abs(D) <= 10)))
