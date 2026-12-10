# dev only (not graded): how many frameshift candidates clear the absolute floors vs the rate caps, by error rate
import sys, re, importlib.util, numpy as np
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
spec = importlib.util.spec_from_file_location('gf', '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'); gf = importlib.util.module_from_spec(spec); spec.loader.exec_module(gf)
gb, e, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
head, feat, seq = M.split_gb(open(gb).read())
mseq, newidx, indels = M.mutate(seq, e, np.random.default_rng(seed))
A, B, P, pg = gf.fs_all(mseq, gf.STOPS['11'])
r27, r28, thr = gf.fs_rules(A, B, P, len(mseq))
truth = np.array(sorted(p for p, _ in indels))
def score(calls):
    pos = np.array([p for d, p in calls])
    if not len(pos): return 0, 0, 0
    hit_calls = sum(1 for p in pos if len(truth) and np.min(np.abs(truth - p)) <= 150)
    hit_truth = sum(1 for t in truth if np.min(np.abs(pos - t)) <= 150)
    return len(pos), hit_calls, hit_truth
for name, thr2 in (('caps', thr), ('floors', (5.0, 5.0, 0.0)), ('floors+1', (6.0, 6.0, 1.0)), ('floors+2', (7.0, 7.0, 2.0))):
    a, b, _ = gf.fs_rules(A, B, P, len(mseq), thr2)
    for rn, c in (('pair', a), ('within', b)):
        n, hc, ht = score(c)
        print('e %g %s %s thr %s calls %d precision %.2f recall %.3f (indels %d)' % (e, name, rn, tuple(round(x, 2) for x in thr2), n, hc / max(n, 1), ht / max(len(truth), 1), len(truth)))
