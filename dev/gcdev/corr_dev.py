# dev: apply --draft switches as homopolymer corrections (+1 shift = remove one base, +2 = add one base), rerun the gene finder
import sys, os, re, io, contextlib, importlib.util, numpy as np
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
spec = importlib.util.spec_from_file_location('g', sys.argv[1]); g = importlib.util.module_from_spec(spec); spec.loader.exec_module(g)
if os.environ.get("FSHP"): g.DRAFT_FS_HP=float(os.environ["FSHP"]); g.DRAFT_FS_OTHER=float(os.environ["FSO"])
SEEDS = [int(x) for x in os.environ.get("SEEDS", "4041,4042").split(",")]
def correct(seq, rows, W=3):
    runs = [(m.start(), m.end()) for m in re.finditer(r'(A{3,}|C{3,}|G{3,}|T{3,})', seq)]
    starts = np.array([a for a, b in runs]); ops = {}
    for pos, sd, sh, h in rows:
        p = pos - 1; j = np.searchsorted(starts, p + W, side='right') - 1
        if j < 0: continue
        a, b = runs[j]
        if a - W <= p <= b + W: ops[a] = 'del' if sh == 1 else 'ins'     # +1 shift = assembly insertion -> remove one base
    out = []; i = 0
    for a in sorted(ops):
        out.append(seq[i:a]); out.append(seq[a] if ops[a] == 'ins' else ''); i = a + (1 if ops[a] == 'del' else 0)
    out.append(seq[i:]); return ''.join(out), len(ops)
for gb in sys.argv[2:]:
    head, feat, seq = M.split_gb(open(gb).read())
    for s in SEEDS:
        mseq, newidx, indels = M.mutate(seq, float(os.environ.get('RATE','1e-3')), np.random.default_rng(s))
        M.write_gb('/tmp/cd'+os.environ.get('FSHP','x')+'.gb', 'X', head, M.lift_features(feat, newidx), mseq)
        with contextlib.redirect_stdout(io.StringIO()):
            T='/tmp/cd'+os.environ.get('FSHP','x'); g.CORRECT=False; g.main(T+'.gb', '11', T+'.gff3'); rows = g.draft_frameshifts(T+'.gb', T+'.gff3')
        f0 = M.grade('/tmp/cd'+os.environ.get('FSHP','x')+'.gb', '/tmp/cd'+os.environ.get('FSHP','x')+'.gff3')
        cseq, n = correct(mseq, rows)
        # lift annotation from mutated to corrected coordinates: approximate via original annotation lifted from truth is not exact;
        # instead grade the corrected genome against the ORIGINAL annotation using an alignment-free proxy: write corrected seq with
        # features lifted from the original through a fresh index built by diffing is complex, so grade against the original file
        # positions only where the correction restored the true sequence length locally -> use gene-level proxy: found% vs original.
        M.write_gb('/tmp/cc'+os.environ.get('FSHP','x')+'.gb', 'X', head, feat, cseq)       # original features (coordinates drift by the net correction error)
        with contextlib.redirect_stdout(io.StringIO()): g.main('/tmp/cc'+os.environ.get('FSHP','x')+'.gb', '11', '/tmp/cc'+os.environ.get('FSHP','x')+'.gff3')
        f1 = M.grade('/tmp/cc'+os.environ.get('FSHP','x')+'.gb', '/tmp/cc'+os.environ.get('FSHP','x')+'.gff3')
        M.write_gb('/tmp/co'+os.environ.get('FSHP','x')+'.gb', 'X', head, feat, seq)
        print('%s seed %d corrections %d | raw found %.2f correct %.2f | corrected found %.2f correct %.2f (graded on original coordinates; drift %+d nt)'
              % (os.path.basename(gb), s, n, f0[0], f0[1], f1[0], f1[1], len(cseq) - len(seq)), flush=True)
