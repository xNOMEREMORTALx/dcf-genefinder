"""dcf_pool_E101.py - development only (not graded): pool the GC-rich bands of L4305, L4329, L4333, L4337.
All three sets are seen data. Measures how big E79 (Delta orders switch rate after GC), E91 (S) and the
E98 slope look when the three rounds are combined. Gary NOMEREMORTAL Mason. Not for medical use."""
import json, math, numpy as np
R = '/home/claude/dcf-genefinder/rounds_out/'
ROUNDS = ('L4305', 'L4329', 'L4333', 'L4337')
LO, HI = 0.63, 0.76
rng = np.random.default_rng(101)

def rk(x):
    x = np.asarray(x, float); o = np.argsort(x, kind='mergesort'); r = np.empty(len(x)); r[o] = np.arange(len(x))
    for v in np.unique(x):
        m = x == v
        if m.sum() > 1: r[m] = r[m].mean()
    return r

def res(y, X):
    A = np.column_stack([np.ones(len(y))] + list(X)); b = np.linalg.lstsq(A, y, rcond=None)[0]; return y - A @ b

def pr(x, y, ctrl):
    a, b = res(rk(x), [rk(c) for c in ctrl]), res(rk(y), [rk(c) for c in ctrl])
    return float(np.corrcoef(a, b)[0, 1])

def perm_p(x, y, ctrl, k=10000):
    obs = pr(x, y, ctrl); a = res(rk(x), [rk(c) for c in ctrl]); b = res(rk(y), [rk(c) for c in ctrl])
    n = sum(abs(np.corrcoef(a, rng.permutation(b))[0, 1]) >= abs(obs) for _ in range(k))
    return (n + 1) / (k + 1)

rows = {}
for r in ROUNDS:
    rows[r] = [d for d in json.load(open(R + r + '_tool_output.txt'))['rows'] if LO <= d['gc'] <= HI]

def col(rs, k): return np.array([d[k] for d in rs], float)

print('per round, GC-rich band (measured GC %.2f-%.2f)' % (LO, HI))
zs = {}
for key, lab in (('delta_median', 'E79 Delta'), ('phase_S', 'E91 S')):
    print('\n' + lab)
    zz = []
    for r in ROUNDS:
        rs = rows[r]; n = len(rs)
        p = pr(col(rs, key), col(rs, 'sw_per_1000_runs'), [col(rs, 'gc')])
        z = math.atanh(p); se = 1 / math.sqrt(n - 4); zz.append((z, se, n))
        print('  %s  n=%2d  partial rho=%+.3f  rho(GC,rate)=%+.3f' % (r, n, p, np.corrcoef(rk(col(rs, 'gc')), rk(col(rs, 'sw_per_1000_runs')))[0, 1]))
    w = np.array([1 / s ** 2 for _, s, _ in zz]); z = np.array([x for x, _, _ in zz])
    zf = (w * z).sum() / w.sum(); Q = (w * (z - zf) ** 2).sum(); df = len(z) - 1
    tau2 = max(0.0, (Q - df) / (w.sum() - (w ** 2).sum() / w.sum()))
    wr = 1 / (1 / w + tau2); zr = (wr * z).sum() / wr.sum(); ser = 1 / math.sqrt(wr.sum())
    I2 = max(0.0, (Q - df) / Q) if Q > 0 else 0.0
    print('  fixed-effect pooled rho = %+.3f [%+.3f, %+.3f]' % (math.tanh(zf), math.tanh(zf - 1.96 / math.sqrt(w.sum())), math.tanh(zf + 1.96 / math.sqrt(w.sum()))))
    print('  random-effects pooled rho = %+.3f [%+.3f, %+.3f]   Q = %.2f (df %d), I2 = %.0f%%, tau2 = %.3f' % (math.tanh(zr), math.tanh(zr - 1.96 * ser), math.tanh(zr + 1.96 * ser), Q, df, 100 * I2, tau2))
    # pooled with round as a covariate
    allr = [d for r in ROUNDS for d in rows[r]]
    dums = [np.array([1.0 if d in rows[r] else 0.0 for d in allr]) for r in ROUNDS[1:]]
    x, y, g = col(allr, key), col(allr, 'sw_per_1000_runs'), col(allr, 'gc')
    a = res(rk(x), [rk(g)] + dums); b = res(rk(y), [rk(g)] + dums)
    pp = float(np.corrcoef(a, b)[0, 1])
    k = 10000; n_ge = sum(abs(np.corrcoef(a, rng.permutation(b))[0, 1]) >= abs(pp) for _ in range(k))
    print('  stacked n=%d, partial rho | GC + round = %+.3f, two-sided perm p = %.4f' % (len(allr), pp, (n_ge + 1) / (k + 1)))
    for drop in ROUNDS:
        keep = [r for r in ROUNDS if r != drop]
        wk = np.array([w[i] for i, r in enumerate(ROUNDS) if r != drop]); zk = np.array([z[i] for i, r in enumerate(ROUNDS) if r != drop])
        print('    leave out %s: fixed rho = %+.3f' % (drop, math.tanh((wk * zk).sum() / wk.sum())))

print('\nE98 slope ln(rate) on ln(Delta), GC-rich, controlling ln-GC and round')
allr = [d for r in ROUNDS for d in rows[r]]
y = np.log(col(allr, 'sw_per_1000_runs')); x = np.log(col(allr, 'delta_median')); g = col(allr, 'gc')
dums = [np.array([1.0 if d in rows[r] else 0.0 for d in allr]) for r in ROUNDS[1:]]
def slope(idx):
    A = np.column_stack([np.ones(len(idx)), x[idx], g[idx]] + [dd[idx] for dd in dums]); return np.linalg.lstsq(A, y[idx], rcond=None)[0][1]
idx = np.arange(len(allr)); s0 = slope(idx)
bs = [slope(rng.integers(0, len(idx), len(idx))) for _ in range(2000)]
print('  n=%d  slope = %+.3f  95%% bootstrap CI [%+.3f, %+.3f]' % (len(idx), s0, np.percentile(bs, 2.5), np.percentile(bs, 97.5)))
