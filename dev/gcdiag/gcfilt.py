# dev: --draft-correct restricted to switches in homopolymers >= MINHP (L4141 drafts, seen data)
import sys, os, io, re, contextlib, importlib.util, numpy as np
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
s = importlib.util.spec_from_file_location('g', '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'); g = importlib.util.module_from_spec(s); s.loader.exec_module(g)
gb, W, seed, MINHP = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
head, feat, seq = M.split_gb(open(gb).read()); p = '%s/m_s%d' % (W, seed)
_, F, _ = g.read_genbank(p + '.gb')
rows = [l.rstrip('\n').split('\t') for l in open(p + '_draft_frameshifts.txt') if not l.startswith('#')]
runs = [(m.start(), m.end()) for m in re.finditer(r'(A{3,}|C{3,}|G{3,}|T{3,})', F)]; st = np.array([a for a, b in runs]); ops = {}
for pos, sd, sh, hp, lab in rows:
    if hp == '-' or len(hp) < MINHP: continue
    q = int(pos) - 1; j = int(np.searchsorted(st, q + 3, side='right')) - 1
    if j >= 0 and runs[j][0] - 3 <= q <= runs[j][1] + 3 and runs[j][1] - runs[j][0] >= MINHP: ops[runs[j][0]] = 'del' if sh == '+1' else 'ins'
out = []; i = 0
for a in sorted(ops): out.append(F[i:a]); out.append(F[a] if ops[a] == 'ins' else ''); i = a + (1 if ops[a] == 'del' else 0)
out.append(F[i:]); C = ''.join(out); q = '/tmp/gcf_%s_%d_%d' % (os.path.basename(W), seed, MINHP)
M.write_gb(q + '.gb', 'X', head, feat, C)
with contextlib.redirect_stdout(io.StringIO()): g.main(q + '.gb', '11', q + '.gff3')
f0 = M.grade(p + '.gb', p + '.gff3')[0]; f1 = M.grade(q + '.gb', q + '.gff3')[0]
print('%s seed %d minhp %d edits %d raw %.2f corrected %.2f gain %+.2f' % (os.path.basename(W), seed, MINHP, len(ops), f0, f1, f1 - f0), flush=True)
