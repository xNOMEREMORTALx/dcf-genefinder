#!/usr/bin/env python3
# DCF L4133 part B harness: --draft direction labels and --draft-correct, on unseen-for-this-feature genomes. Gary NOMEREMORTAL Mason. MIT.
# Usage: python3 -I dcf_draftcorr_L4133.py GENEFINDER.py GENOME.gb WORKDIR
import sys, os, io, contextlib, importlib.util, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import dcf_longread_L4041 as M
spec = importlib.util.spec_from_file_location('g', sys.argv[1]); g = importlib.util.module_from_spec(spec); spec.loader.exec_module(g)
gb, W = sys.argv[2], sys.argv[3]; os.makedirs(W, exist_ok=True)
head, feat, seq = M.split_gb(open(gb).read())
print('DCF L4133-B tool output - %s, %d bp' % (open(gb).read().split()[1], len(seq)))
for s in (4041, 4042):
    mseq, newidx, indels = M.mutate(seq, 1e-3, np.random.default_rng(s))
    kind = {n: ('extra base' if newidx[o + 1] - newidx[o] == 2 else 'missing base') for n, o in indels}; tp = np.array(sorted(kind))
    p = os.path.join(W, 'm_s%d' % s); M.write_gb(p + '.gb', 'X', head, M.lift_features(feat, newidx), mseq)
    g.CORRECT = True
    with contextlib.redirect_stdout(io.StringIO()):
        g.main(p + '.gb', '11', p + '.gff3'); rows = g.draft_frameshifts(p + '.gb', p + '.gff3')
    ok = n = 0
    for pos, sd, sh, h in rows:
        j = int(np.argmin(np.abs(tp - pos)))
        if abs(int(tp[j]) - pos) <= 30: n += 1; ok += (kind[int(tp[j])] == ('extra base' if sh == 1 else 'missing base'))
    f0 = M.grade(p + '.gb', p + '.gff3')
    C = ''.join(l.strip() for l in open(p + '_draft_corrected.fasta') if not l.startswith('>'))
    M.write_gb(p + '_corr.gb', 'X', head, feat, C)
    with contextlib.redirect_stdout(io.StringIO()): g.main(p + '_corr.gb', '11', p + '_corr.gff3')
    f1 = M.grade(p + '_corr.gb', p + '_corr.gff3')
    print('RUN seed %d switches %d matched %d direction_right %.4f raw_found %.2f corrected_found %.2f raw_correct %.2f corrected_correct %.2f drift %d'
          % (s, len(rows), n, ok / max(n, 1), f0[0], f1[0], f0[1], f1[1], len(C) - len(seq)), flush=True)
print('END')
