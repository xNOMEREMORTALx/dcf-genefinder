#!/usr/bin/env python3
# DCF L4137 grader. Usage: python3 -I dcf_grade_L4137.py t4:OUT ... ctl:OUT ...
import sys, os
def runs(p): return [dict(zip(l.split()[1::2], l.split()[2::2])) for l in open(p) if l.startswith('RUN ')]
T4 = []; CT = []
for a in sys.argv[1:]:
    k, p = a.split(':', 1); (T4 if k == 't4' else CT).append(p)
res = []
r4 = [(p, r) for p in T4 for r in runs(p)]
hi = [r for p, r in r4 if float(r['e']) == 0.005]; lo = [r for p, r in r4 if float(r['e']) < 0.005]
res.append(('Q1 Mycoplasma 5e-3: pipeline table 4 in >= 8 of 12 (%d/%d)' % (sum(r['pipe_table'] == '4' for r in hi), len(hi)), len(hi) == 12 and sum(r['pipe_table'] == '4' for r in hi) >= 8))
res.append(('Q2 Mycoplasma 0 and 1e-3: pipeline table 4 in all (%d/%d)' % (sum(r['pipe_table'] == '4' for r in lo), len(lo)), len(lo) == 16 and all(r['pipe_table'] == '4' for r in lo)))
rc = [r for p in CT for r in runs(p)]
res.append(('Q3 controls: pipeline table 11 in all runs (%d/%d)' % (sum(r['pipe_table'] == '11' for r in rc), len(rc)), len(rc) == 28 and all(r['pipe_table'] == '11' for r in rc)))
g4 = sum(float(r['pipe_found']) - float(r['raw_found']) for r in hi) / max(len(hi), 1)
res.append(('Q4 Mycoplasma 5e-3: mean found gain >= +30 points (%+.2f)' % g4, g4 >= 30))
for p in CT:
    R = runs(p); h5 = [r for r in R if float(r['e']) == 0.005]; h3 = [r for r in R if float(r['e']) == 0.001]
    a = sum(float(r['pipe_found']) - float(r['raw_found']) for r in h5) / len(h5); b = sum(float(r['pipe_found']) - float(r['raw_found']) for r in h3) / len(h3)
    res.append(('Q5 %s 5e-3: found gain >= +15 (%+.2f)' % (os.path.basename(p), a), a >= 15))
    res.append(('Q6 %s 1e-3: found gain >= 0 (%+.2f)' % (os.path.basename(p), b), b >= 0))
for k, v in res: print(k, 'PASS' if v else 'FAIL')
print('TOTAL %d of %d' % (sum(v for _, v in res), len(res)))
