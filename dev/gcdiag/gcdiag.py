# dev: classify --draft switches in L4141 drafts (seen data) by truth and homopolymer length
import sys, numpy as np
from collections import Counter
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
gb, W, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
head, feat, seq = M.split_gb(open(gb).read())
mseq, newidx, indels = M.mutate(seq, 1e-3, np.random.default_rng(seed))
kind = {n: ('extra base' if newidx[o + 1] - newidx[o] == 2 else 'missing base') for n, o in indels}; tp = np.array(sorted(kind))
C = Counter()
for l in open('%s/m_s%d_draft_frameshifts.txt' % (W, seed)):
    if l.startswith('#'): continue
    pos, sd, sh, hp, lab = l.rstrip('\n').split('\t'); pos = int(pos) - 1
    L = len(hp) if hp != '-' else 0; Lb = min(L, 6)
    j = int(np.argmin(np.abs(tp - pos))); near = abs(int(tp[j]) - pos) <= 30
    cls = 'native' if not near else ('true-right' if kind[int(tp[j])] == lab else 'true-wrongdir')
    C[(Lb, cls)] += 1
for Lb in sorted({k[0] for k in C}):
    row = {c: C[(Lb, c)] for c in ('true-right', 'true-wrongdir', 'native')}; n = sum(row.values())
    print('hp_len %s%s n %5d  true-right %.2f wrongdir %.2f native %.2f' % (Lb, '+' if Lb == 6 else ' ', n, row['true-right'] / n, row['true-wrongdir'] / n, row['native'] / n))
