import sys, re, os, numpy as np
sys.path.insert(0, '/home/claude/fsdev'); os.environ.setdefault('LMIN', '60')
import vfs_dev as V
sys.path.insert(0, '/home/claude/dcf-genefinder'); import dcf_grade as G
gb = sys.argv[1]; head, feat, seq = V.M.split_gb(open(gb).read())
nat = V.run(seq, -10, -6, 1, -16)
_, cds = G.read_gb(gb)
ends = np.array(sorted([a for a, b, c in cds] + [b for a, b, c in cds]))
inside = np.zeros(len(seq) + 1, bool)
for a, b, c in cds: inside[a - 1:b] = True
pseudo = np.zeros(len(seq) + 1, bool)
for m in re.finditer(r'\n     (gene|CDS)\s+(complement\()?(join\()?<?(\d+)\.\.>?(\d+)[^\n]*((?:\n {21}[^\n]*)*)', feat):
    if '/pseudo' in m.group(6): pseudo[int(m.group(4)) - 1:int(m.group(5))] = True
near_end = np.array([np.min(np.abs(ends - p)) <= 100 for p in nat])
ins = inside[nat]; ps = pseudo[nat]
print('native %d | within 100 nt of an annotated CDS end/start %.2f | inside CDS (not near end) %.2f | in /pseudo gene %.2f | intergenic %.2f'
      % (len(nat), near_end.mean(), (ins & ~near_end).mean(), ps.mean(), (~ins & ~near_end).mean()))
