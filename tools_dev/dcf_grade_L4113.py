#!/usr/bin/env python3
# DCF L4113 grader - bacterial long-read error test on unseen genomes. Gary NOMEREMORTAL Mason. MIT.
# Usage: python3 -I dcf_grade_L4113.py OUT1.txt [OUT2.txt ...]
# Each OUT file is the stdout of tools_dev/dcf_longread_L4041.py (unchanged) run with dcf_genefinder_mobile.py v2.33.
import re, sys

def parse(path):
    runs = []
    for l in open(path):
        if not l.startswith('RUN '): continue
        t = l.split()
        d = {t[i]: t[i + 1] for i in range(1, len(t) - 1, 2)}
        runs.append(d)
    return runs

def f(x):
    try: return float(x)
    except ValueError: return float('nan')

def grade_one(path):
    runs = parse(path); res = {}
    base = [r for r in runs if f(r['e']) == 0.0]
    by = lambda e: [r for r in runs if abs(f(r['e']) - e) < 1e-12]
    if not base or not all(by(e) for e in (1e-4, 1e-3, 5e-3)):
        return {'VOID': 'missing runs'}
    b = base[0]; F0 = f(b['found'])
    mean = lambda rs, k: sum(f(r[k]) for r in rs) / len(rs)
    res['B0'] = b['table'] == '11' and F0 >= 85.0
    res['B1'] = F0 - mean(by(1e-4), 'found') <= 2.0
    d3 = F0 - mean(by(1e-3), 'found'); res['B2'] = 3.0 <= d3 <= 15.0
    res['B3'] = F0 - mean(by(5e-3), 'found') >= 20.0
    # B4: mean frameshift recall at 1e-3 inside the mean printed 95% interval
    rs = by(1e-3)
    rec = [100.0 * f(r['fs_hits']) / max(f(r['indels_in_cds']), 1) for r in rs]
    lo = mean(rs, 'fs_lo'); hi = mean(rs, 'fs_hi'); R = sum(rec) / len(rec)
    res['B4'] = lo <= R <= hi
    # B5: precision proxy = hits / reported at 1e-3 (pooled over seeds) >= 50%
    rep = sum(f(r['fs_reported']) for r in rs); hit = sum(f(r['fs_hits']) for r in rs)
    res['B5'] = rep > 0 and hit / rep >= 0.5
    res['B6'] = all(r['table'] == '11' for r in runs)
    res['_info'] = 'F0 %.2f drop1e-3 %.2f recall %.1f interval %.1f-%.1f precision %s' % (
        F0, d3, R, lo, hi, ('%.2f' % (hit / rep)) if rep else 'NA')
    return res

if __name__ == '__main__':
    tot = ok = 0
    for p in sys.argv[1:]:
        r = grade_one(p)
        print('==', p)
        if 'VOID' in r: print('VOID', r['VOID']); continue
        print(r.pop('_info'))
        for k in sorted(r):
            print(k, 'PASS' if r[k] else 'FAIL'); tot += 1; ok += bool(r[k])
    print('TOTAL %d of %d' % (ok, tot))
