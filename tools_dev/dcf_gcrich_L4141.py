#!/usr/bin/env python3
# DCF L4141 harness - GC-rich --draft penalties (-10 homopolymer / -20 other) on unseen GC-rich genomes. Gary NOMEREMORTAL Mason. MIT.
# Usage: python3 -I dcf_gcrich_L4141.py GENOME.gb WORKDIR
import sys, os, io, contextlib, importlib.util, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); os.environ['LMIN'] = '60'
import dcf_longread_L4041 as M, dcf_vfs_core as V
s = importlib.util.spec_from_file_location('g', os.path.join(H, '..', 'dcf_genefinder_mobile.py')); g = importlib.util.module_from_spec(s); s.loader.exec_module(g)
FS_HP, FS_OTHER, ENTER = -10.0, -20.0, -5.0
g.DRAFT_FS_HP, g.DRAFT_FS_OTHER = FS_HP, FS_OTHER
gb, W = sys.argv[1], sys.argv[2]; os.makedirs(W, exist_ok=True)
head, feat, seq = M.split_gb(open(gb).read())
print('DCF L4141 tool output - %s, %d bp, GC %.3f' % (open(gb).read().split()[1], len(seq), (seq.count('G') + seq.count('C')) / len(seq)), flush=True)
nat = V.run(seq, ENTER, FS_HP, 1.0, FS_OTHER); print('NATIVE per_Mb %.1f' % (len(nat) / len(seq) * 1e6), flush=True)
for sd in (4041, 4042, 4043):
    mseq, newidx, indels = M.mutate(seq, 1e-3, np.random.default_rng(sd)); truth = np.array(sorted(p for p, _ in indels))
    p = os.path.join(W, 'm_s%d' % sd); M.write_gb(p + '.gb', 'X', head, M.lift_features(feat, newidx), mseq)
    g.CORRECT = True
    with contextlib.redirect_stdout(io.StringIO()):
        g.main(p + '.gb', '11', p + '.gff3'); rows = g.draft_frameshifts(p + '.gb', p + '.gff3')
    sw = np.array(sorted(r[0] for r in rows))
    prec = float(np.mean([np.min(np.abs(truth - x)) <= 30 for x in sw])) if len(sw) else float('nan')
    rec = float(np.mean([np.min(np.abs(sw - q)) <= 30 for q in truth])) if len(sw) else 0.0
    f0 = M.grade(p + '.gb', p + '.gff3')[0]
    C = ''.join(l.strip() for l in open(p + '_draft_corrected.fasta') if not l.startswith('>')); M.write_gb(p + '_c.gb', 'X', head, feat, C)
    with contextlib.redirect_stdout(io.StringIO()): g.main(p + '_c.gb', '11', p + '_c.gff3')
    f1 = M.grade(p + '_c.gb', p + '_c.gff3')[0]
    print('RUN seed %d switches %d precision %.4f recall %.4f raw_found %.2f corrected_found %.2f' % (sd, len(sw), prec, rec, f0, f1), flush=True)
print('END')
