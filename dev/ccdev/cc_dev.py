# dev: correct-then-call. Run --draft-correct on a draft, rebuild a GenBank with the corrected sequence, rerun auto code detection.
import sys, os, io, re, contextlib, importlib.util
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
spec = importlib.util.spec_from_file_location('g', '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'); g = importlib.util.module_from_spec(spec); spec.loader.exec_module(g)
for gb in sys.argv[1:]:
    tag = gb.split('/')[-2] + '/' + os.path.basename(gb)
    head, feat, seq = M.split_gb(open(gb).read())
    g.CORRECT = True; w = '/tmp/cc_' + re.sub(r'\W', '_', tag)
    with contextlib.redirect_stdout(io.StringIO()): g.draft_frameshifts(gb, w + '.gff3')
    C = ''.join(l.strip() for l in open(w + '_draft_corrected.fasta') if not l.startswith('>'))
    M.write_gb(w + '_c.gb', 'X', head, feat, C)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf): g.main(w + '_c.gb', 'auto', w + '_c.gff3')
    o = buf.getvalue()
    code = re.search(r'genetic code table (\d+)', o).group(1); m = re.search(r'TGA margin ([-+0-9.]+), 95% interval ([-+0-9.]+)', o)
    fnd = re.search(r'genes found ([0-9.]+)%', o)
    print('%-40s corrected -> table %s margin %s lo %s found %s' % (tag, code, m.group(1) if m else '?', m.group(2) if m else '?', fnd.group(1) if fnd else '?'), flush=True)
