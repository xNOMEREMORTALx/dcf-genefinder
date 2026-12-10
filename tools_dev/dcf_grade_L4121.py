#!/usr/bin/env python3
# DCF L4121 grader (written after the output commit; applies the frozen pre-registration text literally). Gary NOMEREMORTAL Mason. MIT.
import re, sys
txt = open(sys.argv[1]).read().split('######## MAP')[1]          # primary map block only
R = {}
for m in re.finditer(r'== (\S+) (\S+)\n.*?T_obs (\S+) null mean (\S+) sd \S+ excess (\S+) p_upper (\S+) p_lower (\S+)', txt, re.S):
    R[(m.group(1), m.group(2))] = dict(ex=float(m.group(5)), pu=float(m.group(6)), pl=float(m.group(7)))
g = lambda s, r: R[(s, r)]
T = [('H1 KPORE peaks-both p_upper < 0.05', g('KPORE', 'peaks-both')['pu'] < 0.05),
     ('H2 KPORE chiapet-both p_upper < 0.05', g('KPORE', 'chiapet-both')['pu'] < 0.05),
     ('H3 KPORE all-loops p_lower < 0.05', g('KPORE', 'all-loops')['pl'] < 0.05),
     ('H4 Kaux peaks-both p_upper >= 0.05', g('Kaux', 'peaks-both')['pu'] >= 0.05),
     ('H5 KPORE excess > Kaux excess (peaks-both)', g('KPORE', 'peaks-both')['ex'] > g('Kaux', 'peaks-both')['ex']),
     ('H6 nonKv excess > Kv excess (peaks-both)', g('nonKv', 'peaks-both')['ex'] > g('Kv', 'peaks-both')['ex'])]
for k, v in T: print(k, 'PASS' if v else 'FAIL')
print('TOTAL %d of %d; round claim (H1 and H3): %s' % (sum(v for _, v in T), len(T), 'PASS' if T[0][1] and T[2][1] else 'FAIL'))
