import sys,io,re,contextlib,importlib.util,glob
spec=importlib.util.spec_from_file_location('g','/home/claude/dcf-genefinder/dev/dcf_genefinder_v2.35dev_t4guard.py');g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
for p in sys.argv[1:]:
    b=io.StringIO()
    with contextlib.redirect_stdout(b): g.main(p,'auto','/tmp/y.gff3')
    o=b.getvalue(); print(p.split('/')[-1][3:30], 'table', re.search(r'genetic code table (\d+)',o).group(1), 'found', re.search(r'genes found ([0-9.]+)',o).group(1), 'L4133 fired' if 'L4133 rule' in o else '', flush=True)
