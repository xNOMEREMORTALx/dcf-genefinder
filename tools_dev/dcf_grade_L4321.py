#!/usr/bin/env python3
"""DCF L4321 grader. Applies PREREGISTERED_L4321_refgap.txt literally. Gary NOMEREMORTAL Mason. MIT.
Usage: python3 -I dcf_grade_L4321.py TOOL_OUTPUT.txt"""
import re, sys

def parse(block):
    R = {}
    for m in re.finditer(r'== (\S+) (\S+)\n.*?genes (\d+) .*?T_obs (\S+) null mean (\S+) sd \S+ excess (\S+) p_upper (\S+) p_lower (\S+)', block, re.S):
        R[(m.group(1), m.group(2))] = dict(n=int(m.group(3)), ex=float(m.group(6)), pu=float(m.group(7)), pl=float(m.group(8)))
    return R

def qc(txt, path):
    m = re.search(r'QC map %s loops (\d+)\nQC   ref ref_peaks\S* both-anchor loops kept (\d+)\nQC   ref ref_chiapet\S* both-anchor loops kept (\d+)' % re.escape(path), txt)
    assert m, 'QC lines missing for ' + path
    loops, kp, kc = map(int, m.groups())
    return loops >= 20000 and kp >= 2000 and kc >= 2000, (loops, kp, kc)

def main():
    txt = open(sys.argv[1]).read()
    blocks = txt.split('######## MAP ')[1:]
    assert len(blocks) == 3, 'expected three map blocks'
    res, gaps = [], []
    for i, b in enumerate(blocks, 1):
        path = b.split('\n', 1)[0].strip()
        ok, q = qc(txt, path)
        R = parse(b)
        ok = ok and R[('KPORE', 'peaks-both')]['n'] == 79
        print('MAP%d %s QC %s -> %s' % (i, path, q, 'OK' if ok else 'VOID'))
        if not ok: continue
        gap = R[('KPORE', 'chiapet-both')]['ex'] - R[('KPORE', 'peaks-both')]['ex']
        gaps.append(gap)
        print('  KPORE excess chiapet %+.4f (p %.4f) peaks %+.4f (p %.4f) gap %+.4f; all-loops %+.4f p_lower %.4f' % (
            R[('KPORE', 'chiapet-both')]['ex'], R[('KPORE', 'chiapet-both')]['pu'], R[('KPORE', 'peaks-both')]['ex'],
            R[('KPORE', 'peaks-both')]['pu'], gap, R[('KPORE', 'all-loops')]['ex'], R[('KPORE', 'all-loops')]['pl']))
        res.append(('G%d gap = excess(chiapet) - excess(peaks) > 0' % i, gap > 0))
        res.append(('D%d KPORE all-loops p_lower < 0.05' % i, R[('KPORE', 'all-loops')]['pl'] < 0.05))
    if len(gaps) == 3:
        res.append(('P  mean gap over the three maps > 0.02 (mean %+.4f)' % (sum(gaps) / 3), sum(gaps) / 3 > 0.02))
    for k, v in res: print(k, 'PASS' if v else 'FAIL')
    print('TOTAL %d of %d graded' % (sum(v for _, v in res), len(res)))
    return 0

if __name__ == '__main__':
    sys.exit(main())
