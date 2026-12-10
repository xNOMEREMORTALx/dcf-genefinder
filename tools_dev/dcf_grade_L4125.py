#!/usr/bin/env python3
# DCF L4125 grader - GC prior for the genetic-code call (v2.34dev) on unseen genomes. Gary NOMEREMORTAL Mason. MIT.
# Usage: python3 -I dcf_grade_L4125.py ROLE:OUT34.txt:DIR33:DIR34 ...   ROLE = gcrich | table4
#   OUT34 = stdout of dcf_longread_L4041.py with v2.34dev; DIR33/DIR34 = its output dirs with v2.33 and v2.34dev.
import os, re, sys, filecmp
def runs(p):
    R = []
    for l in open(p):
        if l.startswith('RUN '):
            t = l.split(); R.append({t[i]: t[i + 1] for i in range(1, len(t) - 1, 2)})
    return R
res = []; gc_ok = []; t4 = {}; same = []; fired = []
for arg in sys.argv[1:]:
    role, out, d33, d34 = arg.split(':')
    for r in runs(out):
        e = float(r['e']); name = 'm_e%g_s%s' % (e, r['seed'])
        log = open(os.path.join(d34, name + '.log')).read()
        if role == 'gcrich': gc_ok.append(r['table'] == '11')
        else: t4[(e, r['seed'])] = r['table']
        if 'L4125 rule' in log: fired.append((role, name))
        else: same.append(filecmp.cmp(os.path.join(d33, name + '.gff3'), os.path.join(d34, name + '.gff3'), shallow=False))
P1 = bool(gc_ok) and all(gc_ok)
P2 = t4.get((0.0, '4041')) == '4'
P3 = all(t4.get((e, s)) == '4' for e in (1e-4, 1e-3) for s in ('4041', '4042', '4043'))
P4 = bool(same) and all(same)
print('P1 GC-rich genomes code 11 at every rate/seed:', 'PASS' if P1 else 'FAIL', '(%d/%d)' % (sum(gc_ok), len(gc_ok)))
print('P2 table-4 control called 4 at rate 0:', 'PASS' if P2 else 'FAIL', t4.get((0.0, '4041')))
print('P3 table-4 control called 4 at 1e-4 and 1e-3:', 'PASS' if P3 else 'FAIL', sorted(t4.items()))
print('P4 byte-identical to v2.33 where the guard did not fire:', 'PASS' if P4 else 'FAIL', '(%d/%d runs)' % (sum(same), len(same)))
print('guard fired on:', fired or 'none')
print('TOTAL %d of 4' % (P1 + P2 + P3 + P4))
