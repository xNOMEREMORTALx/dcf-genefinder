#!/usr/bin/env python3
"""DCF L4325 grader. Applies PREREGISTERED_L4325_sizematch.txt literally. Gary NOMEREMORTAL Mason. MIT.
Usage: python3 -I dcf_grade_L4325.py TOOL_OUTPUT.txt"""
import re, sys
def main():
    txt = open(sys.argv[1]).read()
    assert re.search(r'^genes 79$', txt, re.M), 'KPORE did not resolve to 79 -> round void'
    blocks = txt.split('######## MAP ')[1:]
    assert len(blocks) == 3, 'expected three map blocks'
    res = []
    for i, b in enumerate(blocks, 1):
        path = b.split('\n', 1)[0].strip()
        if 'VOID-QC' in b:
            print('MAP%d %s VOID' % (i, path)); continue
        g = lambda pat: float(re.search(pat, b).group(1))
        ep, ec, ea = g(r'EX peaks (\S+)'), g(r'EX chiapet (\S+)'), g(r'EX all (\S+)')
        pa, pct = g(r'EX all \S+ p_lower (\S+)'), g(r'PERCENTILE (\S+)')
        print('MAP%d %s ex_peaks %+.4f ex_chiapet %+.4f percentile %.3f all %+.4f p_lower %.4f' % (i, path, ep, ec, pct, ea, pa))
        res += [('S%d ChIA-PET excess >= 95th percentile of size-matched peak draws' % i, pct >= 0.95),
                ('G%d gap excess(chiapet) - excess(peaks) > 0' % i, ec - ep > 0),
                ('D%d KPORE all-loops p_lower < 0.05' % i, pa < 0.05)]
    for k, v in res: print(k, 'PASS' if v else 'FAIL')
    print('TOTAL %d of %d graded' % (sum(v for _, v in res), len(res)))
    return 0
if __name__ == '__main__':
    sys.exit(main())
