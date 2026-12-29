"""dcf_grade_L4305.py - grader for L4305 (leads E87, E82, E79, E77). Reads only the raw harness output.
P1-P4 are copied byte-for-byte from dcf_grade_L4301.py. P5 is new and grades the E87 selection fix itself.
Quality gates enforce the E84 rule: a correlation needs n >= 10 or the band is not scored."""
import sys, json
d = json.load(open(sys.argv[1])); rows = d['rows']
HI = [r for r in rows if 0.63 <= r['gc'] <= 0.76]
LO = [r for r in rows if 0.28 <= r['gc'] <= 0.43]
n = len(rows)
assert n >= 10, 'E84 quality gate: fewer than 10 genomes overall -> round VOID (%d)' % n
def spear(p):
    k = len(p)
    rx = {v: i for i, v in enumerate(sorted(set(x for x, _ in p)))}
    ry = {v: i for i, v in enumerate(sorted(set(y for _, y in p)))}
    mx = sum(rx[x] for x, _ in p) / k; my = sum(ry[y] for _, y in p) / k
    num = sum((rx[x] - mx) * (ry[y] - my) for x, y in p)
    dx = sum((rx[x] - mx) ** 2 for x, _ in p) ** .5
    dy = sum((ry[y] - my) ** 2 for _, y in p) ** .5
    return num / (dx * dy) if dx and dy else 0.0
rate = lambda r: r['sw_per_1000_runs']
def rho(band, key):
    if len(band) < 10: return None
    return spear([(r[key], rate(r)) for r in band if r[key] is not None])
rd_hi, rg_hi, rs_hi = rho(HI, 'delta_median'), rho(HI, 'gc'), rho(HI, 'phase_S')
rs_lo = rho(LO, 'phase_S'); rg_lo = rho(LO, 'gc')
span = (max(rate(r) for r in HI) / min(rate(r) for r in HI)) if len(HI) >= 10 and min(rate(r) for r in HI) > 0 else None
res = []
res.append(('P1', rd_hi is not None and abs(rd_hi) < 0.4,
            'within the GC-rich band, Delta_median no longer orders the rate: rho = %s, need |rho| < 0.4  [decides E79]'
            % ('n/a (band n=%d < 10, not scored)' % len(HI) if rd_hi is None else '%+.3f' % rd_hi)))
res.append(('P2', rg_hi is not None and abs(rg_hi) < 0.5,
            'the GC-rich band is narrow enough that GC itself no longer orders the rate: rho = %s, need |rho| < 0.5'
            % ('n/a' if rg_hi is None else '%+.3f' % rg_hi)))
res.append(('P3', rs_lo is not None and abs(rs_lo) < 0.5,
            'within the AT-rich band, phase S is unstable: rho = %s, need |rho| < 0.5  [tests E83]'
            % ('n/a (band n=%d < 10, not scored)' % len(LO) if rs_lo is None else '%+.3f' % rs_lo)))
res.append(('P4', span is not None and span >= 3.0,
            'the rate still varies within the GC-rich band: max/min = %s, need >= 3.0  [is anything left to explain?]'
            % ('n/a' if span is None else '%.2fx' % span)))
res.append(('P5', len(HI) >= 10,
            'E87: selecting on measured GC fills the GC-rich band: n = %d, need >= 10  [L4301 reached 6 by name]'
            % len(HI)))
tot = 0
for k, ok, why in res:
    print('%s: %s -> %s' % (k, why, 'PASS' if ok else 'FAIL')); tot += ok
print('TOTAL %d of 5' % tot)
print('\nband sizes: GC-rich %d, AT-rich %d, total %d' % (len(HI), len(LO), n))
print('GC-rich band also: rho(phase S, rate) = %s' % ('n/a' if rs_hi is None else '%+.3f' % rs_hi))
print('AT-rich band also: rho(GC, rate) = %s' % ('n/a' if rg_lo is None else '%+.3f' % rg_lo))
sl = d.get('selection_log', {})
print('\nE87 selection log: %s' % json.dumps(sl))
dr = d.get('dropped', [])
print('dropped after selection: %d' % len(dr))
for a, why in dr: print('   %-20s %s' % (a, why))
for name, band in (('GC-RICH', HI), ('AT-RICH', LO)):
    print('\n  %s band' % name)
    print('  %-34s %6s %7s %9s %9s' % ('organism', 'GC', 'S', 'sw/1000', 'd_median'))
    for r in sorted(band, key=lambda r: r['gc']):
        print('  %-34s %6.3f %7s %9.2f %9.4f' % (r['definition'].replace('DEFINITION', '').strip()[:34],
              r['gc'], r['phase_S'], rate(r), r['delta_median']))
out = [r for r in rows if r not in HI and r not in LO]
if out:
    print('\n  measured GC landed outside both bands (reported, not scored): %d' % len(out))
    for r in sorted(out, key=lambda r: r['gc']):
        print('  %-34s %6.3f  (API said %.1f%%)' % (r['definition'].replace('DEFINITION', '').strip()[:34],
              r['gc'], r.get('api_gc_percent', float('nan'))))
