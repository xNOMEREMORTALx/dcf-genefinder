import sys, os, importlib.util, numpy as np
from collections import Counter
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
spec = importlib.util.spec_from_file_location('g', '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'); g = importlib.util.module_from_spec(spec); spec.loader.exec_module(g)
C = Counter()
for gb in sys.argv[1:]:
    head, feat, seq = M.split_gb(open(gb).read())
    mseq, newidx, indels = M.mutate(seq, 1e-3, np.random.default_rng(4041))
    kind = {n: ('ins' if newidx[o + 1] - newidx[o] == 2 else 'del') for n, o in indels}
    tp = np.array(sorted(kind))
    M.write_gb('/tmp/dd.gb', 'X', head, M.lift_features(feat, newidx), mseq)
    import io, contextlib
    with contextlib.redirect_stdout(io.StringIO()): rows = g.draft_frameshifts('/tmp/dd.gb', '/tmp/dd.gff3')
    for pos, sd, sh, h in rows:
        j = np.argmin(np.abs(tp - pos))
        if abs(tp[j] - pos) <= 30: C[(os.path.basename(gb), sd, sh, kind[int(tp[j])])] += 1
for k in sorted(C): print(k, C[k])
