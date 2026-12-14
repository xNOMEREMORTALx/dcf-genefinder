#!/usr/bin/env python3
# DCF L4145 grader. Usage: python3 -I dcf_grade_L4145.py OUT1 OUT2 ...
import sys, re, os
tot = ok = 0; nA = nB = 0
for p in sys.argv[1:]:
    t = open(p).read()
    if 'VOID' in t or 'RUN ' not in t: print('==', os.path.basename(p), 'VOID'); continue
    al = re.search(r'ALIGN coverage (\S+)', t); cov = float(al.group(1))
    if cov < 0.95: print('==', os.path.basename(p), 'VOID coverage %.3f' % cov); continue
    r = dict(zip(*[iter(re.search(r'^RUN (.*)$', t, re.M).group(1).split())] * 2)); f = lambda k: float(r[k])
    A = f('indels_per_Mb') <= 10
    nA += A; nB += (not A)
    if A:
        res = [('R1 class A: genes found within 1.0 point of the reference (%+.2f)' % (f('asm_found') - f('ref_found')), abs(f('asm_found') - f('ref_found')) <= 1.0),
               ('R2 class A: code 11 on assembly and reference (%s/%s)' % (r['asm_table'], r['ref_table']), r['asm_table'] == '11' and r['ref_table'] == '11'),
               ('R3 class A: --draft precision < 0.10 (%s)' % r['precision'], not (f('precision') >= 0.10)),
               ('R4 class A: --draft-correct costs <= 2 points (%+.2f)' % (f('corr_found') - f('asm_found')), f('corr_found') - f('asm_found') >= -2.0)]
    else:
        res = [('R5 class B: --draft recall >= 0.20 (%s)' % r['recall'], f('recall') >= 0.20),
               ('R6 class B: --draft precision >= 0.30 (%s)' % r['precision'], f('precision') >= 0.30),
               ('R7 class B: --draft-correct does not lower genes found (%+.2f)' % (f('corr_found') - f('asm_found')), f('corr_found') >= f('asm_found')),
               ('R2 class B: code 11 on assembly (%s)' % r['asm_table'], r['asm_table'] == '11')]
    print('== %s indels/Mb %s class %s' % (os.path.basename(p), r['indels_per_Mb'], 'A' if A else 'B'))
    for k, v in res: print(k, 'PASS' if v else 'FAIL'); tot += 1; ok += v
print('assemblies class A %d, class B %d' % (nA, nB)); print('TOTAL %d of %d' % (ok, tot))
