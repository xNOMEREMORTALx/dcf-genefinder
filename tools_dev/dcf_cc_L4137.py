#!/usr/bin/env python3
# DCF L4137 harness - "correct, then call": v2.35 --draft-correct, then the v2.35dev (L4133 guard) auto code call on the
# corrected genome. Gary NOMEREMORTAL Mason. MIT. Not for medical use.
# Usage: python3 -I dcf_cc_L4137.py GENOME.gb WORKDIR
import sys, os, io, re, contextlib, importlib.util, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import dcf_longread_L4041 as M
def load(p, n):
    s = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
g = load(os.path.join(H, '..', 'dcf_genefinder_mobile.py'), 'g35')
h = load(os.path.join(H, '..', 'dev', 'dcf_genefinder_v2.35dev_t4guard.py'), 'g35dev')
def call(mod, gb, out):
    b = io.StringIO()
    with contextlib.redirect_stdout(b): mod.main(gb, 'auto', out)
    o = b.getvalue(); t = re.search(r'genetic code table (\d+)', o).group(1)
    m = re.search(r'TGA margin ([-+0-9.]+), 95% interval ([-+0-9.]+)', o)
    return t, M.grade(gb, out)[0], (m.group(1), m.group(2)) if m else ('?', '?'), 'L4133 rule' in o
gb, W = sys.argv[1], sys.argv[2]; os.makedirs(W, exist_ok=True)
head, feat, seq = M.split_gb(open(gb).read())
print('DCF L4137 tool output - %s, %d bp, GC %.3f' % (open(gb).read().split()[1], len(seq), (seq.count('G') + seq.count('C')) / len(seq)), flush=True)
for e in (0.0, 1e-3, 5e-3):
    for s in ((4041,) if e == 0 else (4041, 4042, 4043)):
        mseq, newidx, _ = M.mutate(seq, e, np.random.default_rng(s)); p = os.path.join(W, 'm_e%g_s%d' % (e, s))
        M.write_gb(p + '.gb', 'X', head, M.lift_features(feat, newidx), mseq)
        t0, f0, m0, _ = call(g, p + '.gb', p + '.gff3')
        g.CORRECT = True
        with contextlib.redirect_stdout(io.StringIO()): g.draft_frameshifts(p + '.gb', p + '.gff3')
        C = ''.join(l.strip() for l in open(p + '_draft_corrected.fasta') if not l.startswith('>'))
        M.write_gb(p + '_c.gb', 'X', head, feat, C)
        t1, f1, m1, fired = call(h, p + '_c.gb', p + '_c.gff3')
        t2, f2, _, _ = call(g, p + '_c.gb', p + '_c35.gff3')
        print('RUN e %g seed %d raw_table %s raw_found %.2f raw_margin %s raw_lo %s pipe_table %s pipe_found %.2f pipe_margin %s pipe_lo %s guard_fired %d corr_v235_table %s corr_v235_found %.2f'
              % (e, s, t0, f0, m0[0], m0[1], t1, f1, m1[0], m1[1], fired, t2, f2), flush=True)
print('END')
