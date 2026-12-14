# dev: oracle partial correction - fix only TRUE indels in runs >= MINHP, exactly; grade on original features (as the harnesses do)
import sys, io, re, contextlib, importlib.util, numpy as np
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
s = importlib.util.spec_from_file_location('g', '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'); g = importlib.util.module_from_spec(s); s.loader.exec_module(g)
gb, seed, frac = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
head, feat, seq = M.split_gb(open(gb).read()); mseq, newidx, indels = M.mutate(seq, 1e-3, np.random.default_rng(seed))
rng = np.random.default_rng(1); fix = {n for n, o in indels if rng.random() < frac}
kind = {n: (newidx[o + 1] - newidx[o] == 2) for n, o in indels}      # True = extra base in draft
out = []; i = 0
for n in sorted(fix):
    out.append(mseq[i:n])
    if kind[n]: i = n + 1                       # drop the extra base
    else: out.append(mseq[n]); i = n           # restore the missing base (duplicate run base)
out.append(mseq[i:]); C = ''.join(out)
q = '/tmp/oracle_%d' % int(frac * 100); M.write_gb(q + '.gb', 'X', head, feat, C)
with contextlib.redirect_stdout(io.StringIO()): g.main(q + '.gb', '11', q + '.gff3')
print('fix fraction %.2f fixed %d of %d -> found (original features) %.2f, drift %+d' % (frac, len(fix), len(indels), M.grade(q + '.gb', q + '.gff3')[0], len(C) - len(seq)), flush=True)
