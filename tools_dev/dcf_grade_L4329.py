#!/usr/bin/env python3
"""DCF L4329 grader. Applies PREREGISTERED_L4329_musclesplit.txt literally. Gary NOMEREMORTAL Mason. MIT.
Map order in the tool output is fixed by the runner command: MUSCLE1, MUSCLE2, NONMUSCLE1, NONMUSCLE2.
Usage: python3 -I dcf_grade_L4329.py TOOL_OUTPUT.txt"""
import re, sys
def main():
    txt = open(sys.argv[1]).read()
    assert re.search(r'^genes 79$', txt, re.M), 'KPORE did not resolve to 79 -> round void'
    blocks = txt.split('######## MAP ')[1:]
    assert len(blocks) == 4, 'expected four map blocks'
    labels = ['MUSCLE1', 'MUSCLE2', 'NONMUSCLE1', 'NONMUSCLE2']
    res, V = [], {}
    for lab, b in zip(labels, blocks):
        path = b.split('\n', 1)[0].strip()
        if 'VOID-QC' in b:
            print(lab, path, 'VOID'); continue
        g = lambda pat: float(re.search(pat, b).group(1))
        V[lab] = dict(ep=g(r'EX peaks (\S+)'), ec=g(r'EX chiapet (\S+)'), pa=g(r'EX all \S+ p_lower (\S+)'), ea=g(r'EX all (\S+)'), pct=g(r'PERCENTILE (\S+)'))
        v = V[lab]
        print('%-10s %s ex_peaks %+.4f ex_chiapet %+.4f pct %.3f all %+.4f p_lower %.4f' % (lab, path, v['ep'], v['ec'], v['pct'], v['ea'], v['pa']))
        if lab.startswith('MUSCLE'):
            res.append(('M-%s all-loop deficit ABSENT, p_lower >= 0.05' % lab, v['pa'] >= 0.05))
        else:
            res.append(('N-%s all-loop deficit PRESENT, p_lower < 0.05' % lab, v['pa'] < 0.05))
        res.append(('G-%s gap excess(chiapet) - excess(peaks) > 0' % lab, v['ec'] - v['ep'] > 0))
    if len(V) == 4:
        mm = (V['MUSCLE1']['ep'] + V['MUSCLE2']['ep']) / 2; nm = (V['NONMUSCLE1']['ep'] + V['NONMUSCLE2']['ep']) / 2
        res.append(('C  mean peak-ref excess muscle %+.4f > non-muscle %+.4f' % (mm, nm), mm > nm))
    for k, v in res: print(k, 'PASS' if v else 'FAIL')
    print('TOTAL %d of %d graded' % (sum(v for _, v in res), len(res)))
    return 0
if __name__ == '__main__':
    sys.exit(main())
