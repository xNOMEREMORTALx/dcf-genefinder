import sys, os, numpy as np
os.environ.setdefault('LMIN', '60'); sys.path.insert(0, '/home/claude/fsdev'); import vfs_dev as V
gb = sys.argv[1]; head, feat, seq = V.M.split_gb(open(gb).read())
mseq, newidx, indels = V.M.mutate(seq, 1e-3, np.random.default_rng(4041)); truth = np.array(sorted(p for p, _ in indels))
V.FEAT.clear(); V.run(mseq, -10, -6, 1, -16); F = np.array(V.FEAT)
lab = np.array([np.min(np.abs(truth - p)) <= 30 for p in F[:, 0]])
for name, col in (('d_oldstop', 1), ('d_newstart', 2)):
    for l, nm in ((True, 'TRUE'), (False, 'FALSE')):
        x = F[lab == l, col]; print(name, nm, len(x), 'quantiles 10/25/50/75/90', np.percentile(x, [10, 25, 50, 75, 90]).astype(int))
