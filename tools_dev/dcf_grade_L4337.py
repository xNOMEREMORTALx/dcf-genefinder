"""dcf_grade_L4337.py - grader for L4337 (GC-rich band; leads E79, E91, E98, E102 after the E101 pooled check).
Reads only the raw harness output. Scoring band = GC recomputed from the fetched sequence, 0.63-0.76.
Rate = switches per 1,000 homopolymer runs. Partial Spearman as in L4333 (residuals of ranks on rank of GC,
10,000 permutations, seed 4337). P4 slope = OLS of ln(rate) on ln(Delta_median) WITH GC as a second regressor
(the form used in the E101 development pool); 95% CI from 2,000 bootstrap resamples of genomes, seed 4337.
Quality gate: fewer than 30 scored genomes voids the round."""
import sys, json
import numpy as np
d = json.load(open(sys.argv[1])); rows = d['rows']
HI = [r for r in rows if 0.63 <= r['gc'] <= 0.76]
n = len(rows)
assert len(HI) >= 30, 'quality gate: fewer than 30 scored GC-rich genomes -> round VOID (%d)' % len(HI)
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


def partial(band, key, ctrl='gc', perms=10000, seed=4337):
    B = [r for r in band if r[key] is not None and r[ctrl] is not None]
    if len(B) < 10: return None
    x = ranks([r[key] for r in B]); y = ranks([rate(r) for r in B]); z = ranks([r[ctrl] for r in B])
    ex, ey = resid(x, z), resid(y, z)
    c = lambda a, b: float((a @ b) / np.sqrt((a @ a) * (b @ b)))
    obs = c(ex, ey)
    rng = np.random.default_rng(seed)
    null = np.array([c(rng.permutation(ex), ey) for _ in range(perms)])
    return obs, float((np.sum(null >= obs) + 1) / (perms + 1)), float((np.sum(np.abs(null) >= abs(obs)) + 1) / (perms + 1)), len(B)


def slope(band, boots=2000, seed=4337):
    B = [r for r in band if r['delta_median'] and r['delta_median'] > 0 and rate(r) > 0]
    if len(B) < 10: return None
    lx = np.log([r['delta_median'] for r in B]); ly = np.log([rate(r) for r in B])
    f = lambda i: np.polyfit(lx[i], ly[i], 1)[0]
    s = float(f(np.arange(len(B))))
    rng = np.random.default_rng(seed)
    bs = np.array([f(rng.integers(0, len(B), len(B))) for _ in range(boots)])
    return s, float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))





def slope_gc(band, boots=2000, seed=4337):
    B = [r for r in band if r['delta_median'] and r['delta_median'] > 0 and rate(r) > 0]
    lx = np.log([r['delta_median'] for r in B]); ly = np.log([rate(r) for r in B]); gc = np.array([r['gc'] for r in B])
    def f(i):
        A = np.column_stack([np.ones(len(i)), lx[i], gc[i]]); return np.linalg.lstsq(A, ly[i], rcond=None)[0][1]
    s = float(f(np.arange(len(B))))
    rng = np.random.default_rng(seed)
    bs = np.array([f(rng.integers(0, len(B), len(B))) for _ in range(boots)])
    return s, float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


ph = partial(HI, 'delta_median'); ps = partial(HI, 'phase_S'); sl = slope_gc(HI)
rgh = spear([r['gc'] for r in HI], [rate(r) for r in HI])
log = d.get('selection_log', {}).get('gc_rich', {})
fmt = lambda p: 'partial rho = %+.3f, one-sided p = %.4f, two-sided p = %.4f, n = %d' % p
res = [
    ('P1', ph[0] > 0 and ph[1] < 0.05, 'partial rho(Delta, rate | GC): %s; need rho > 0 and one-sided p < 0.05  [E79]' % fmt(ph)),
    ('P2', 0.10 <= ph[0] <= 0.55, 'partial rho(Delta, rate | GC) = %+.3f; need 0.10 <= rho <= 0.55  [E101 pooled size]' % ph[0]),
    ('P3', ps[0] > 0 and ps[1] < 0.05, 'partial rho(S, rate | GC): %s; need rho > 0 and one-sided p < 0.05  [E91]' % fmt(ps)),
    ('P4', sl[1] > 0 and sl[2] < 1.0, 'slope of ln(rate) on ln(Delta) with GC = %.3f, CI [%.3f, %.3f]; need CI lower > 0 and upper < 1  [E98]' % sl),
    ('P5', rgh > 0.30, 'rho(GC, rate) = %+.3f; need > +0.30  [E102 GC still drives rate at high GC]' % rgh),
    ('P6', len(HI) >= 60 and 'skipped_seen_accession' in log,
     'scored n = %d (need >= 60) and selector v2 accession-skip log present (%s; %d skipped)  [E100 method]'
     % (len(HI), 'skipped_seen_accession' in log, len(log.get('skipped_seen_accession', [])))),
]
tot = 0
for k, ok, why in res:
    print('%s: %s -> %s' % (k, why, 'PASS' if ok else 'FAIL')); tot += ok
print('TOTAL %d of 6' % tot)
print('\nGC-rich plain rho: Delta %+.3f, GC %+.3f, S %+.3f, rho(GC,Delta) %+.3f' % (
      spear([r['delta_median'] for r in HI], [rate(r) for r in HI]), rgh,
      spear([r['phase_S'] for r in HI], [rate(r) for r in HI]), spear([r['gc'] for r in HI], [r['delta_median'] for r in HI])))
print('\nselection log: %s' % json.dumps(d.get('selection_log', {})))
dr = d.get('dropped', []); print('dropped after selection: %d' % len(dr))
for a, why in dr: print('   %-20s %s' % (a, why))
print('\n  %-34s %6s %7s %9s %9s' % ('organism', 'GC', 'S', 'sw/1000', 'd_median'))
for r in sorted(HI, key=lambda r: r['gc']):
    print('  %-34s %6.3f %7s %9.2f %9.4f' % (r['definition'].replace('DEFINITION', '').strip()[:34], r['gc'], r['phase_S'], rate(r), r['delta_median']))
out = [r for r in rows if r not in HI]
if out:
    print('\n  measured GC outside the scoring band (reported, not scored): %d' % len(out))
    for r in out: print('  %-34s %6.3f  (API %.1f%%)' % (r['definition'].replace('DEFINITION', '').strip()[:34], r['gc'], r['api_gc_percent']))
