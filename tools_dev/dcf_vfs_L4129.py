#!/usr/bin/env python3
# DCF L4129 - frameshift-aware Viterbi (draft-assembly mode), frozen evaluation harness. Gary NOMEREMORTAL Mason. MIT.
# States N, C0, C1, C2 over the gene finder's self-trained coding scores; genes end only at in-frame stops; a frame switch
# costs FS_HP at homopolymers (runs >= 3, +-2 nt) and FS_OTHER elsewhere; a reported switch needs >= LMIN nt of coding
# on both sides. Parameters fixed from development on the L4113 genomes (Borrelia, Coxiella, B. longum).
# Usage: python3 -I dcf_vfs_L4129.py GENOME.gb
import os, sys, re
os.environ['LMIN'] = '60'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import dcf_vfs_core as V
ENTER, FS_HP, FS_OTHER = -5.0, -6.0, -16.0
RATES = [0.0, 1e-4, 1e-3, 5e-3]; SEEDS = [4041, 4042, 4043]
gb = sys.argv[1]; head, feat, seq = V.M.split_gb(open(gb).read())
print('DCF L4129 tool output - %s, %d bp' % (open(gb).read().split()[1], len(seq)))
nat = V.run(seq, ENTER, FS_HP, 1.0, FS_OTHER)
print('NATIVE switches %d per_Mb %.1f' % (len(nat), len(nat) / len(seq) * 1e6))
for e in RATES[1:]:
    for s in SEEDS:
        mseq, newidx, indels = V.M.mutate(seq, e, np.random.default_rng(s))
        sw = V.run(mseq, ENTER, FS_HP, 1.0, FS_OTHER); truth = np.array(sorted(p for p, _ in indels))
        prec = float(np.mean([np.min(np.abs(truth - p)) <= 30 for p in sw])) if len(sw) and len(truth) else float('nan')
        rec = float(np.mean([np.min(np.abs(sw - q)) <= 30 for q in truth])) if len(sw) and len(truth) else 0.0
        print('RUN e %g seed %d switches %d indels %d precision %.4f recall %.4f' % (e, s, len(sw), len(truth), prec, rec), flush=True)
print('END')
