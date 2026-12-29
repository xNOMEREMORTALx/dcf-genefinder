#!/usr/bin/env python3
"""DCF L4313 grader. Applies PREREGISTERED_L4313_newtissue_hic.txt literally. Gary NOMEREMORTAL Mason. MIT.
Usage: python3 -I dcf_grade_L4313.py TOOL_OUTPUT.txt"""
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
    assert len(blocks) == 2, 'expected two map blocks'
    total = passed = 0
    for i, b in enumerate(blocks, 1):
        path = b.split('\n', 1)[0].strip()
        ok, q = qc(txt, path)
        R = parse(b)
        sizes = {k[0]: v['n'] for k, v in R.items()}
        ok = ok and sizes.get('KPORE') == 79 and sizes.get('Kaux') == 17 and sizes.get('Kv') == 40 and sizes.get('nonKv') == 39
        print('MAP%d %s QC loops/peaks-kept/chiapet-kept %s gene sets %s -> %s' % (i, path, q, sizes, 'OK' if ok else 'VOID'))
        if not ok: continue
        T = [('M%d.1 KPORE peaks-both p_upper < 0.05' % i, R[('KPORE', 'peaks-both')]['pu'] < 0.05),
             ('M%d.2 KPORE all-loops p_lower < 0.05' % i, R[('KPORE', 'all-loops')]['pl'] < 0.05),
             ('M%d.3 KPORE excess > Kaux excess (peaks-both)' % i, R[('KPORE', 'peaks-both')]['ex'] > R[('Kaux', 'peaks-both')]['ex'])]
        for k, v in T: print(k, 'PASS' if v else 'FAIL')
        total += len(T); passed += sum(v for _, v in T)
        print('  descriptive: KPORE chiapet-both excess %+.4f p_upper %.4f; Kv %+.4f vs nonKv %+.4f (peaks-both)' % (
            R[('KPORE', 'chiapet-both')]['ex'], R[('KPORE', 'chiapet-both')]['pu'], R[('Kv', 'peaks-both')]['ex'], R[('nonKv', 'peaks-both')]['ex']))
    print('TOTAL %d of %d graded' % (passed, total))
    return 0

if __name__ == '__main__':
    sys.exit(main())
