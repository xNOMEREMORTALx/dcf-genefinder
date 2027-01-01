"""dcf_grade_L4333.py - grader for L4333 (leads E99, E79, E91, E98). Reads only the raw harness output.
Scoring bands are decided by GC recomputed from the fetched sequence, as in L4305. Rate = switches per 1,000
homopolymer runs. Partial Spearman = Pearson of residuals after regressing the RANKS of x and y on the rank
of the control. One-sided/two-sided p from 10,000 permutations of the x-residuals, fixed seed 4333.
Slope = OLS of ln(rate) on ln(Delta_median); 95% CI from 2,000 bootstrap resamples of genomes, seed 4333.
E84 gate: fewer than 10 genomes overall voids the round; a band with n < 10 is not scored and its
predictions FAIL."""
import sys, json
import numpy as np
d = json.load(open(sys.argv[1])); rows = d['rows']
HI = [r for r in rows if 0.63 <= r['gc'] <= 0.76]
MID = [r for r in rows if 0.45 <= r['gc'] <= 0.58]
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


def partial(band, key, ctrl='gc', perms=10000, seed=4333):
    B = [r for r in band if r[key] is not None and r[ctrl] is not None]
    if len(B) < 10: return None
    x = ranks([r[key] for r in B]); y = ranks([rate(r) for r in B]); z = ranks([r[ctrl] for r in B])
    ex, ey = resid(x, z), resid(y, z)
    c = lambda a, b: float((a @ b) / np.sqrt((a @ a) * (b @ b)))
    obs = c(ex, ey)
    rng = np.random.default_rng(seed)
    null = np.array([c(rng.permutation(ex), ey) for _ in range(perms)])
    return obs, float((np.sum(null >= obs) + 1) / (perms + 1)), float((np.sum(np.abs(null) >= abs(obs)) + 1) / (perms + 1)), len(B)


def slope(band, boots=2000, seed=4333):
    B = [r for r in band if r['delta_median'] and r['delta_median'] > 0 and rate(r) > 0]
    if len(B) < 10: return None
    lx = np.log([r['delta_median'] for r in B]); ly = np.log([rate(r) for r in B])
    f = lambda i: np.polyfit(lx[i], ly[i], 1)[0]
    s = float(f(np.arange(len(B))))
    rng = np.random.default_rng(seed)
    bs = np.array([f(rng.integers(0, len(B), len(B))) for _ in range(boots)])
    return s, float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))



pm = partial(MID, 'delta_median'); ph = partial(HI, 'delta_median') if len(HI) >= 30 else None
ps = partial(HI, 'phase_S') if len(HI) >= 30 else None
sl = slope(HI) if len(HI) >= 30 else None
rg = lambda B: spear([r['gc'] for r in B], [rate(r) for r in B]) if len(B) >= 10 else None
rgm, rgh = rg(MID), rg(HI)
fmt = lambda p: 'n/a (band not scored)' if p is None else 'partial rho = %+.3f, one-sided p = %.4f, two-sided p = %.4f, n = %d' % p
f3 = lambda v: 'n/a' if v is None else '%+.3f' % v
res = [
    ('P1', pm is not None and pm[0] > 0 and pm[1] < 0.05,
     'MID band: partial rho(Delta, rate | GC): %s; need rho > 0 and one-sided p < 0.05  [E99]' % fmt(pm)),
    ('P2', rgm is not None and abs(rgm) < 0.5, 'MID band is a control: rho(GC, rate) = %s, need |rho| < 0.5  [validity for P1]' % f3(rgm)),
    ('P3', ph is not None and ph[0] > 0 and ph[1] < 0.05,
     'GC-rich band: partial rho(Delta, rate | GC): %s; need rho > 0 and one-sided p < 0.05  [E79, third set]' % fmt(ph)),
    ('P4', ps is not None and ps[0] > 0 and ps[1] < 0.05,
     'GC-rich band: partial rho(S, rate | GC): %s; need rho > 0 and one-sided p < 0.05  [E91 at n = 40]' % fmt(ps)),
    ('P5', sl is not None and sl[0] > 0 and sl[2] < 1.0,
     'GC-rich band: ln(rate) on ln(Delta) slope = %s; need point > 0 and 95%% CI upper < 1  [E98 sub-linear]'
     % ('n/a' if sl is None else '%.3f, CI [%.3f, %.3f]' % sl)),
    ('P6', rgh is not None and abs(rgh) < 0.5, 'GC-rich band is a control: rho(GC, rate) = %s, need |rho| < 0.5  [validity for P3-P5]' % f3(rgh)),
    ('P7', len(MID) >= 10 and len(HI) >= 30, 'selector fills bands: MID %d (need >= 10), GC-rich %d (need >= 30)  [method]' % (len(MID), len(HI))),
]
tot = 0
for k, ok, why in res:
    print('%s: %s -> %s' % (k, why, 'PASS' if ok else 'FAIL')); tot += ok
print('TOTAL %d of 7' % tot)
print('\nband sizes: MID %d, GC-rich %d, total %d' % (len(MID), len(HI), n))
for name, B in (('MID', MID), ('GC-rich', HI)):
    if len(B) >= 10:
        print('%s plain rho: Delta %+.3f, GC %+.3f, S %+.3f, rho(GC,Delta) %+.3f' % (name,
              spear([r['delta_median'] for r in B], [rate(r) for r in B]), spear([r['gc'] for r in B], [rate(r) for r in B]),
              spear([r['phase_S'] for r in B], [rate(r) for r in B]), spear([r['gc'] for r in B], [r['delta_median'] for r in B])))
print('\nselection log: %s' % json.dumps(d.get('selection_log', {})))
dr = d.get('dropped', []); print('dropped after selection: %d' % len(dr))
for a, why in dr: print('   %-20s %s' % (a, why))
for name, band in (('MID', MID), ('GC-RICH', HI)):
    print('\n  %s band' % name); print('  %-34s %6s %7s %9s %9s' % ('organism', 'GC', 'S', 'sw/1000', 'd_median'))
    for r in sorted(band, key=lambda r: r['gc']):
        print('  %-34s %6.3f %7s %9.2f %9.4f' % (r['definition'].replace('DEFINITION', '').strip()[:34], r['gc'], r['phase_S'], rate(r), r['delta_median']))
out = [r for r in rows if r not in HI and r not in MID]
if out:
    print('\n  measured GC outside scoring bands (reported, not scored): %d' % len(out))
    for r in out: print('  %-34s %6.3f  (API %.1f%%)' % (r['definition'].replace('DEFINITION', '').strip()[:34], r['gc'], r['api_gc_percent']))
