# dev: full pipeline = v2.35 --draft-correct, then v2.35dev (L4133 guard) auto code call on the corrected genome
import sys, os, io, re, contextlib, importlib.util
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
def load(p, n):
    s = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
g = load('/home/claude/dcf-genefinder/dcf_genefinder_mobile.py', 'g'); h = load('/home/claude/dcf-genefinder/dev/dcf_genefinder_v2.35dev_t4guard.py', 'h')
for gb in sys.argv[1:]:
    tag = gb.split('/')[-2] + '/' + os.path.basename(gb); w = '/tmp/c3_' + re.sub(r'\W', '_', tag)
    head, feat, seq = M.split_gb(open(gb).read()); g.CORRECT = True
    with contextlib.redirect_stdout(io.StringIO()): g.draft_frameshifts(gb, w + '.gff3')
    C = ''.join(l.strip() for l in open(w + '_draft_corrected.fasta') if not l.startswith('>')); M.write_gb(w + '_c.gb', 'X', head, feat, C)
    b = io.StringIO()
    with contextlib.redirect_stdout(b): h.main(w + '_c.gb', 'auto', w + '_c.gff3')
    o = b.getvalue(); m = re.search(r'TGA margin ([-+0-9.]+), 95% interval ([-+0-9.]+)', o)
    print('%-34s table %s margin %s lo %s found %s %s' % (tag, re.search(r'genetic code table (\d+)', o).group(1), m.group(1), m.group(2), re.search(r'genes found ([0-9.]+)', o).group(1), 'L4133 fired' if 'L4133 rule' in o else ''), flush=True)
