"""dcf_grade_L4329.py - grader for L4329 (leads E89, E79, E91, E90). Reads only the raw harness output.
Scoring bands are decided by GC recomputed from the fetched sequence, as in L4305. Rate = switches per 1,000
homopolymer runs. Partial Spearman = Pearson of residuals after regressing the RANKS of x and y on the rank
of the control. One-sided/two-sided p from 10,000 permutations of the x-residuals, fixed seed 4329.
Slope = OLS of ln(rate) on ln(Delta_median); 95% CI from 2,000 bootstrap resamples of genomes, seed 4329.
E84 gate: fewer than 10 genomes overall voids the round; a band with n < 10 is not scored and its
predictions FAIL."""
import sys, json
import numpy as np
d = json.load(open(sys.argv[1])); rows = d['rows']
HI = [r for r in rows if 0.63 <= r['gc'] <= 0.76]
LO = [r for r in rows if 0.28 <= r['gc'] <= 0.43]
n = len(rows)
assert n >= 10, 'E84 quality gate: fewer than 10 genomes overall -> round VOID (%d)' % n
rate = lambda r: r['sw_per_1000_runs']


def ranks(v):
    v = np.asarray(v, float); o = np.argsort(v, kind='mergesort'); r = np.empty(len(v)); r[o] = np.arange(len(v))
    for u in np.unique(v):                       # average ranks for ties
        m = v == u
        if m.sum() > 1: r[m] = r[m].mean()
    return r


def resid(y, x):
    X = np.column_stack([np.ones(len(x)), x]); b = np.linalg.lstsq(X, y, rcond=None)[0]; return y - X @ b


def spear(x, y):
    a, b = ranks(x), ranks(y); a -= a.mean(); b -= b.mean()
    return float((a @ b) / np.sqrt((a @ a) * (b @ b)))


def partial(band, key, ctrl='gc', perms=10000, seed=4329):
    B = [r for r in band if r[key] is not None and r[ctrl] is not None]
    if len(B) < 10: return None
    x = ranks([r[key] for r in B]); y = ranks([rate(r) for r in B]); z = ranks([r[ctrl] for r in B])
    ex, ey = resid(x, z), resid(y, z)
    c = lambda a, b: float((a @ b) / np.sqrt((a @ a) * (b @ b)))
    obs = c(ex, ey)
    rng = np.random.default_rng(seed)
    null = np.array([c(rng.permutation(ex), ey) for _ in range(perms)])
    return obs, float((np.sum(null >= obs) + 1) / (perms + 1)), float((np.sum(np.abs(null) >= abs(obs)) + 1) / (perms + 1)), len(B)


def slope(band, boots=2000, seed=4329):
    B = [r for r in band if r['delta_median'] and r['delta_median'] > 0 and rate(r) > 0]
    if len(B) < 10: return None
    lx = np.log([r['delta_median'] for r in B]); ly = np.log([rate(r) for r in B])
    f = lambda i: np.polyfit(lx[i], ly[i], 1)[0]
    s = float(f(np.arange(len(B))))
    rng = np.random.default_rng(seed)
    bs = np.array([f(rng.integers(0, len(B), len(B))) for _ in range(boots)])
    return s, float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


p1 = partial(HI, 'delta_median'); p3 = partial(HI, 'phase_S'); p5 = partial(LO, 'delta_median')
rg_hi = spear([r['gc'] for r in HI], [rate(r) for r in HI]) if len(HI) >= 10 else None
sl = slope(HI)
fmt = lambda p: 'n/a (band not scored)' if p is None else 'partial rho = %+.3f, one-sided p = %.4f, two-sided p = %.4f, n = %d' % p
res = [
    ('P1', p1 is not None and p1[0] > 0 and p1[1] < 0.05,
     'GC-rich band: Delta orders the rate controlling for GC: %s; need rho > 0 and one-sided p < 0.05  [E89/E79]' % fmt(p1)),
    ('P2', rg_hi is not None and abs(rg_hi) < 0.5,
     'GC-rich band is a control: rho(GC, rate) = %s, need |rho| < 0.5  [validity]' % ('n/a' if rg_hi is None else '%+.3f' % rg_hi)),
    ('P3', p3 is not None and p3[2] >= 0.05,
     'GC-rich band: S adds nothing to GC: %s; need two-sided p >= 0.05  [E91]' % fmt(p3)),
    ('P4', sl is not None and sl[1] > 0 and sl[1] <= 1.0 <= sl[2],
     'GC-rich band: ln(rate) vs ln(Delta) slope = %s; need 95%% CI above 0 and containing 1  [E79 proportionality]'
     % ('n/a' if sl is None else '%.3f, CI [%.3f, %.3f]' % sl)),
    ('P5', p5 is not None and p5[0] > 0 and p5[1] < 0.05,
     'AT-rich band: Delta orders the rate controlling for GC: %s; need rho > 0 and one-sided p < 0.05  [E89 generality]' % fmt(p5)),
    ('P6', len(HI) >= 10 and len(LO) >= 10,
     'E90 selector fills both bands: GC-rich %d, AT-rich %d, need >= 10 each  [method]' % (len(HI), len(LO))),
]
tot = 0
for k, ok, why in res:
    print('%s: %s -> %s' % (k, why, 'PASS' if ok else 'FAIL')); tot += ok
print('TOTAL %d of 6' % tot)
print('\nband sizes: GC-rich %d, AT-rich %d, total %d' % (len(HI), len(LO), n))
for name, B in (('GC-rich', HI), ('AT-rich', LO)):
    if len(B) >= 10:
        print('%s plain rho: Delta %+.3f, GC %+.3f, S %+.3f, rho(GC,Delta) %+.3f' % (name,
              spear([r['delta_median'] for r in B], [rate(r) for r in B]),
              spear([r['gc'] for r in B], [rate(r) for r in B]),
              spear([r['phase_S'] for r in B], [rate(r) for r in B]),
              spear([r['gc'] for r in B], [r['delta_median'] for r in B])))
print('\nselection log: %s' % json.dumps(d.get('selection_log', {})))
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
    print('\n  measured GC outside both bands (reported, not scored): %d' % len(out))
    for r in out: print('  %-34s %6.3f' % (r['definition'].replace('DEFINITION', '').strip()[:34], r['gc']))
