#!/usr/bin/env python3
# DCF L4133 grader. Usage: python3 -I dcf_grade_L4133.py A M1_v234.out:M1_v235.out:DIR34:DIR35 ... -- B T1_B.out:low T3_B.out:low T2_B.out:high
import sys, os, filecmp
a = sys.argv[1:]; k = a.index('--'); A = a[1:k]; B = a[k + 2:]
def runs(p):
    return [dict(zip(l.split()[1::2], l.split()[2::2])) for l in open(p) if l.startswith('RUN ')]
res = []
low = []; hi45 = []; same = []; fired = []
for arg in A:
    o34, o35, d34, d35 = arg.split(':'); r34 = runs(o34); r35 = runs(o35)
    for x in r35:
        e = float(x['e'])
        if e < 0.005: low.append(x['table'] == '4')
        name = 'm_e%g_s%s' % (e, x['seed'])
        if 'L4133 rule' in open(os.path.join(d35, name + '.log')).read(): fired.append(name)
        else: same.append(filecmp.cmp(os.path.join(d34, name + '.gff3'), os.path.join(d35, name + '.gff3'), shallow=False))
    n34 = sum(x['table'] == '4' for x in r34 if float(x['e']) == 0.005); n35 = sum(x['table'] == '4' for x in r35 if float(x['e']) == 0.005)
    hi45.append((n34, n35))
t34 = sum(a for a, b in hi45); t35 = sum(b for a, b in hi45)
res += [('A1 code 4 at rates 0, 1e-4, 1e-3 (v2.35dev), %d/%d' % (sum(low), len(low)), bool(low) and all(low)),
        ('A2 at 5e-3: v2.35dev table-4 calls >= v2.34 and >= 5 of 9 (v2.34 %d, v2.35 %d)' % (t34, t35), t35 >= t34 and t35 >= 5),
        ('A3 byte-identical to v2.34 where the rule did not fire, %d/%d' % (sum(same), len(same)), bool(same) and all(same))]
for arg in B:
    p, cls = arg.split(':'); R = runs(p)
    d = min(float(x['direction_right']) for x in R); gain = sum(float(x['corrected_found']) - float(x['raw_found']) for x in R) / len(R)
    res.append(('B1 %s direction right >= 0.90 (min over seeds %.3f)' % (os.path.basename(p), d), d >= 0.90))
    if cls == 'low': res.append(('B2 %s correction gain >= 3 points (mean %+.2f)' % (os.path.basename(p), gain), gain >= 3.0))
    else: res.append(('B3 %s GC-rich: correction gain < 3 points (mean %+.2f)' % (os.path.basename(p), gain), gain < 3.0))
for k_, v in res: print(k_, 'PASS' if v else 'FAIL')
print('fired on:', fired or 'none'); print('TOTAL %d of %d' % (sum(v for _, v in res), len(res)))
