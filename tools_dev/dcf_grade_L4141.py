#!/usr/bin/env python3
# DCF L4141 grader. Usage: python3 -I dcf_grade_L4141.py OUT1 OUT2 OUT3
import sys, re, os
tot = ok = 0
for p in sys.argv[1:]:
    t = open(p).read(); nat = float(re.search(r'NATIVE per_Mb (\S+)', t).group(1))
    R = [dict(zip(l.split()[1::2], l.split()[2::2])) for l in t.splitlines() if l.startswith('RUN ')]
    m = lambda k: sum(float(r[k]) for r in R) / len(R)
    gain = m('corrected_found') - m('raw_found')
    res = [('G1 precision >= 0.70 (%.3f)' % m('precision'), m('precision') >= 0.70), ('G2 recall >= 0.25 (%.3f)' % m('recall'), m('recall') >= 0.25),
           ('G3 native switches <= 200 per Mb (%.1f)' % nat, nat <= 200), ('G4 correction gain >= -1 point (%+.2f)' % gain, gain >= -1.0)]
    print('==', os.path.basename(p))
    for k, v in res: print(k, 'PASS' if v else 'FAIL'); tot += 1; ok += v
print('TOTAL %d of %d' % (ok, tot))
