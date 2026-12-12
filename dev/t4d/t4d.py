# dev: correction with table-4 stops vs table-11 stops; report first-pass TGA lower bound of the v2.35 call on the corrected genome
import sys, os, io, re, contextlib, importlib.util
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
s = importlib.util.spec_from_file_location('g', '/home/claude/t4d/gf_draftT.py'); g = importlib.util.module_from_spec(s); s.loader.exec_module(g)
tb = sys.argv[1]
for gb in sys.argv[2:]:
    head, feat, seq = M.split_gb(open(gb).read()); g.CORRECT = True; g.DRAFT_TABLE = tb
    w = '/tmp/t4d_%s_%s' % (tb, re.sub(r'\W', '_', gb[-40:]))
    with contextlib.redirect_stdout(io.StringIO()): g.draft_frameshifts(gb, w + '.gff3')
    C = ''.join(l.strip() for l in open(w + '_draft_corrected.fasta') if not l.startswith('>')); M.write_gb(w + '_c.gb', 'X', head, feat, C)
    b = io.StringIO()
    with contextlib.redirect_stdout(b): g.main(w + '_c.gb', 'auto', w + '_c.gff3')
    o = b.getvalue(); m = re.search(r'TGA margin ([-+0-9.]+), 95% interval ([-+0-9.]+)', o)
    print('draft-stops %s %-28s table %s margin %s lo %s found %.1f' % (tb, gb.split('/')[-2] + '/' + os.path.basename(gb)[:16], re.search(r'genetic code table (\d+)', o).group(1), m.group(1), m.group(2), M.grade(w + '_c.gb', w + '_c.gff3')[0]), flush=True)
