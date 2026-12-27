"""dcf_grade_L4289.py - grader for L4289. Reads only the raw harness output."""
import sys, json
d = json.load(open(sys.argv[1])); rows = sorted(d['rows'], key=lambda r: r['gc'])
assert len(rows) >= 5, 'quality gate: fewer than 5 genomes returned -> round is VOID (%d)' % len(rows)
lo, hi = rows[0], rows[-1]
v1 = [r['tag'] for r in rows if not (r['at_rate'] and r['gc_rate'] and
      max(r['at_rate'], r['gc_rate']) / min(r['at_rate'], r['gc_rate']) < 2.0)]
v2 = hi['runs_per_Mb'] < lo['runs_per_Mb'] and hi['sw_per_Mb'] > lo['sw_per_Mb']
v3 = hi['sw_per_1000_runs'] >= 2.0 * lo['sw_per_1000_runs']
S = [(r['phase_S'], r['sw_per_1000_runs']) for r in rows if r['phase_S'] is not None]
def spearman(p):
    n = len(p)
    rx = {v: i for i, v in enumerate(sorted(set(x for x, _ in p)))}
    ry = {v: i for i, v in enumerate(sorted(set(y for _, y in p)))}
    mx = sum(rx[x] for x, _ in p) / n; my = sum(ry[y] for _, y in p) / n
    num = sum((rx[x] - mx) * (ry[y] - my) for x, y in p)
    dx = sum((rx[x] - mx) ** 2 for x, _ in p) ** .5; dy = sum((ry[y] - my) ** 2 for _, y in p) ** .5
    return num / (dx * dy) if dx and dy else 0.0
rho = spearman(S) if len(S) >= 5 else None
v4 = rho is not None and rho < -0.5
tot = 0
for k, ok, why in [('V1', not v1, 'AT-run and GC-run rates within 2x inside each genome' + ('' if not v1 else ' (failed: %s)' % v1)),
                   ('V2', v2, 'highest-GC genome has FEWER runs/Mb (%.0f vs %.0f) but MORE switches/Mb (%.1f vs %.1f)' % (hi['runs_per_Mb'], lo['runs_per_Mb'], hi['sw_per_Mb'], lo['sw_per_Mb'])),
                   ('V3', v3, 'per-run rate at highest GC >= 2x lowest (%.2f vs %.2f)' % (hi['sw_per_1000_runs'], lo['sw_per_1000_runs'])),
                   ('V4', v4, 'Spearman(phase S, per-run rate) = %s, target < -0.5' % (round(rho, 3) if rho is not None else 'n/a'))]:
    print('%s: %s -> %s' % (k, why, 'PASS' if ok else 'FAIL')); tot += ok
print('TOTAL %d of 4' % tot)
print('\n  %-10s %-34s %6s %7s %9s %9s %8s %7s %7s' % ('tag', 'organism', 'GC', 'S', 'sw/Mb', 'runs/Mb', 'sw/1000', 'AT', 'GC'))
for r in rows:
    org = r['definition'].replace('DEFINITION', '').strip()[:34]
    print('  %-10s %-34s %6.3f %7s %9.1f %9.0f %8.2f %7s %7s' % (r['tag'], org, r['gc'], r['phase_S'],
          r['sw_per_Mb'], r['runs_per_Mb'], r['sw_per_1000_runs'], r['at_rate'], r['gc_rate']))
