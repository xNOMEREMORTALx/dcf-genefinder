#!/usr/bin/env python3
"""DCF L4337 grader. Applies PREREGISTERED_L4337_matchedref.txt literally. Gary NOMEREMORTAL Mason. MIT.
Usage: python3 -I dcf_grade_L4337.py TOOL_OUTPUT.txt"""
import re, sys
def main():
    txt = open(sys.argv[1]).read()
    assert all(g == '79' for g in re.findall(r'^genes (\d+)$', txt, re.M)) and re.search(r'^genes 79$', txt, re.M), 'KPORE did not resolve to 79 -> round void'
    res = []
    for i, b in enumerate(txt.split('######## MAP ')[1:], 1):
        path = b.split('\n', 1)[0].strip()
        if 'VOID-QC' in b: print('MAP%d %s VOID' % (i, path)); continue
        E = {k: (float(e), float(p)) for k, e, p in re.findall(r'EX (\S+) (\S+) p_\w+ (\S+)', b)}
        print('MAP%d %s ' % (i, path) + ' '.join('%s %+.4f (p %.4f)' % (k, *v) for k, v in E.items()))
        res += [('C1-%d KPORE excess at matched-ChIA-PET-anchored loops, p_upper < 0.05' % i, E['cchiapet'][1] < 0.05),
                ('C2-%d excess(matched ChIA-PET) > excess(matched peaks)' % i, E['cchiapet'][0] > E['cpeaks'][0]),
                ('C3-%d excess(matched ChIA-PET) > excess(T-cell ChIA-PET)' % i, E['cchiapet'][0] > E['tchiapet'][0]),
                ('D-%d KPORE all-loops p_lower < 0.05' % i, E['all'][1] < 0.05)]
    for k, v in res: print(k, 'PASS' if v else 'FAIL')
    print('TOTAL %d of %d graded' % (sum(v for _, v in res), len(res)))
    return 0
if __name__ == '__main__':
    sys.exit(main())
