"""dcf_grade_L4293.py - grader for L4293. Reads only the raw harness output."""
import sys, json
d = json.load(open(sys.argv[1])); rows = d['rows']
gcs = [r['gc'] for r in rows]
assert len(rows) >= 8, 'quality gate: fewer than 8 genomes -> round is VOID (%d)' % len(rows)
assert max(gcs) - min(gcs) >= 0.35, 'quality gate: GC span %.3f < 0.35 -> round is VOID' % (max(gcs) - min(gcs))
def spear(p):
    n = len(p)
    rx = {v: i for i, v in enumerate(sorted(set(x for x, _ in p)))}
    ry = {v: i for i, v in enumerate(sorted(set(y for _, y in p)))}
    mx = sum(rx[x] for x, _ in p) / n; my = sum(ry[y] for _, y in p) / n
    num = sum((rx[x] - mx) * (ry[y] - my) for x, y in p)
    dx = sum((rx[x] - mx) ** 2 for x, _ in p) ** .5
    dy = sum((ry[y] - my) ** 2 for _, y in p) ** .5
    return num / (dx * dy) if dx and dy else 0.0
rate = lambda r: r['sw_per_1000_runs']
rows_S = [r for r in rows if r['phase_S'] is not None]
rho_d = spear([(r['delta_median'], rate(r)) for r in rows])
rho_S = spear([(r['phase_S'], rate(r)) for r in rows_S])
rho_g = spear([(r['gc'], rate(r)) for r in rows])
# discordant-pair test: where S and GC disagree on order, which one does the rate follow?
sw_S = sw_G = 0
for i in range(len(rows_S)):
    for j in range(i + 1, len(rows_S)):
        a, b = rows_S[i], rows_S[j]
        ds = (a['phase_S'] > b['phase_S']) - (a['phase_S'] < b['phase_S'])
        dg = (a['gc'] > b['gc']) - (a['gc'] < b['gc'])
        dr = (rate(a) > rate(b)) - (rate(a) < rate(b))
        if ds and dg and ds != dg and dr:
            if dr == ds: sw_S += 1
            else: sw_G += 1
u1 = abs(rho_d) < 0.4
u2 = rho_S > 0.7
u3 = rho_g > 0.7
u4 = (sw_S + sw_G) > 0 and sw_S > (sw_S + sw_G) / 2
tot = 0
for k, ok, why in [('U1', u1, 'Delta_median stays uncorrelated with the per-run rate: rho = %+.3f, need |rho| < 0.4  [grades the E79 refutation]' % rho_d),
                   ('U2', u2, 'phase S predicts the rate: rho = %+.3f, need > 0.7' % rho_S),
                   ('U3', u3, 'GC predicts the rate: rho = %+.3f, need > 0.7' % rho_g),
                   ('U4', u4, 'discordant pairs where S and GC disagree: rate follows S in %d, GC in %d' % (sw_S, sw_G))]:
    print('%s: %s -> %s' % (k, why, 'PASS' if ok else 'FAIL')); tot += ok
print('TOTAL %d of 4' % tot)
print('\n  %-34s %6s %7s %9s %9s %9s' % ('organism', 'GC', 'S', 'sw/1000', 'd_median', 'recoup'))
for r in sorted(rows, key=lambda r: r['gc']):
    print('  %-34s %6.3f %7s %9.2f %9.4f %9s' % (r['definition'].replace('DEFINITION', '').strip()[:34],
          r['gc'], r['phase_S'], rate(r), r['delta_median'], r['recoup_hp_bases']))
