#!/usr/bin/env python3
# DCF L4129 grader. Usage: python3 -I dcf_grade_L4129.py VFS_OUT.txt:L4041_V233_OUT.txt [...]
import sys, re
tot = ok = 0
for arg in sys.argv[1:]:
    vf, lr = arg.split(':'); t = open(vf).read()
    nat = float(re.search(r'NATIVE switches \d+ per_Mb (\S+)', t).group(1))
    R = [dict(zip(l.split()[1::2], l.split()[2::2])) for l in t.splitlines() if l.startswith('RUN ')]
    r3 = [r for r in R if float(r['e']) == 1e-3]
    rec = sum(float(r['recall']) for r in r3) / len(r3); prec = sum(float(r['precision']) for r in r3) / len(r3)
    old = [dict(zip(l.split()[1::2], l.split()[2::2])) for l in open(lr) if l.startswith('RUN ') and float(l.split()[2]) == 1e-3]
    orec = sum(float(r['fs_hits']) / max(float(r['indels_in_cds']), 1) for r in old) / len(old) if old else float('nan')
    res = [('P1 recall at 1e-3 >= 0.20', rec >= 0.20), ('P2 precision at 1e-3 >= 0.45', prec >= 0.45),
           ('P3 recall >= 10x v2.33 reporter recall', rec >= 10 * orec), ('P4 native switches <= 500 per Mb', nat <= 500)]
    print('==', vf, 'recall %.3f precision %.3f v2.33_recall %.4f native_per_Mb %.1f' % (rec, prec, orec, nat))
    for k, v in res: print(k, 'PASS' if v else 'FAIL'); tot += 1; ok += v
print('TOTAL %d of %d' % (ok, tot))
