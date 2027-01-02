"""dcf_grade_L4385.py - grader for L4385 (E107, E106, E104). Gary NOMEREMORTAL Mason. MIT.
Usage: python3 -I dcf_grade_L4385.py rounds_out/L4385_tool_output.txt
rate = sw_per_1000_runs, S = phase_S, GC = measured GC fraction; errors on the ln(rate) scale.
Frozen models (development fits on seen rounds; see PREREGISTERED_L4385):
  A_pool  (148 genomes L4337 + L4345, GC 0.63-0.76): ln r = -0.6733 + 0.2476 GC + 0.7234 ln S
  A_int   (same 148): ln r = -25.6399 + 38.2113 GC + 6.0702 ln S - 8.1234 GC ln S
  A_gc    (same 148): ln r = -0.3121 + 4.5410 GC
  L4345   (frozen in L4345): ln r = -0.1542 + 0.5476 GC + 0.5655 ln S
  B_low   (50 seen genomes, GC < 0.50): ln r = -3.3088 + 4.5666 GC + 0.5997 ln S
  B_gc    (same 50): ln r = -0.6682 + 3.3010 GC"""
import sys, json, math
import numpy as np

def A_pool(g, s): return -0.6733 + 0.2476 * g + 0.7234 * np.log(s)
def A_int(g, s): return -25.6399 + 38.2113 * g + 6.0702 * np.log(s) - 8.1234 * g * np.log(s)
def A_gc(g, s): return -0.3121 + 4.5410 * g
def L4345(g, s): return -0.1542 + 0.5476 * g + 0.5655 * np.log(s)
def B_low(g, s): return -3.3088 + 4.5666 * g + 0.5997 * np.log(s)
def B_gc(g, s): return -0.6682 + 3.3010 * g

def ranks(a):
    a = np.asarray(a, float); o = np.argsort(a, kind='mergesort'); r = np.empty(len(a)); r[o] = np.arange(len(a))
    for v in np.unique(a):
        m = a == v
        if m.sum() > 1: r[m] = r[m].mean()
    return r

def signflip_p(d, reps=20000, seed=4385):
    d = np.asarray(d); obs = d.mean(); rng = np.random.default_rng(seed)
    null = np.array([(d * rng.choice((-1, 1), len(d))).mean() for _ in range(reps)])
    return float((np.sum(null <= obs) + 1) / (reps + 1))

def resid(y, x):
    A = np.c_[np.ones(len(x)), x]; return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]

def partial_spearman(s, y, g, reps=20000, seed=4385):
    rs, ry = resid(ranks(s), ranks(g)), resid(ranks(y), ranks(g))
    r = float(np.corrcoef(rs, ry)[0, 1]); rng = np.random.default_rng(seed)
    null = np.array([np.corrcoef(rng.permutation(rs), ry)[0, 1] for _ in range(reps)])
    return r, float((np.sum(null >= r) + 1) / (reps + 1))

def perm_mean_gt(a, b, reps=20000, seed=4385):
    obs = a.mean() - b.mean(); z = np.r_[a, b]; rng = np.random.default_rng(seed); k = len(a); c = 0
    for _ in range(reps):
        p = rng.permutation(z); c += (p[:k].mean() - p[k:].mean()) >= obs
    return float(obs), float((c + 1) / (reps + 1))

def arrays(rows):
    g = np.array([r['gc'] for r in rows]); s = np.array([r['phase_S'] for r in rows])
    return g, s, np.log([r['sw_per_1000_runs'] for r in rows])

d = json.load(open(sys.argv[1]))
rows = [r for r in (d['rows'] if isinstance(d, dict) else d) if r.get('phase_S') and r.get('sw_per_1000_runs')]
A = [r for r in rows if r['sel_band'] == 'gc_rich' and 0.63 <= r['gc'] <= 0.76]
B = [r for r in rows if r['sel_band'] == 'at_mid' and 0.25 <= r['gc'] <= 0.50]
print('scored: band A n = %d (gate >= 30), band B n = %d (gate >= 40)' % (len(A), len(B)))
T = []
if len(A) >= 30:
    g, s, y = arrays(A)
    ep, ei, eg = np.abs(y - A_pool(g, s)), np.abs(y - A_int(g, s)), np.abs(y - A_gc(g, s))
    p1 = signflip_p(ep - eg); bias = float((y - A_pool(g, s)).mean())
    lo, hi = ep[g < 0.67], ep[g >= 0.67]; dd, p7 = perm_mean_gt(lo, hi) if len(lo) >= 5 and len(hi) >= 5 else (float('nan'), 1.0)
    T += [('P1', ep.mean() < eg.mean() and p1 < 0.05, 'A: MAE pooled GC+lnS %.4f vs GC-only %.4f, one-sided sign-flip p = %.4f; need lower and p < 0.05' % (ep.mean(), eg.mean(), p1)),
          ('P2', ei.mean() >= ep.mean() - 0.01, 'A: MAE with GC x lnS term %.4f vs without %.4f; need not lower by more than 0.01' % (ei.mean(), ep.mean())),
          ('P3', ep.mean() <= 0.20 and abs(bias) <= 0.10, 'A: MAE pooled %.4f (need <= 0.20), bias %+.4f (need |bias| <= 0.10)' % (ep.mean(), bias)),
          ('P7', p7 < 0.10, 'A: mean |error| GC<0.67 minus GC>=0.67 = %+.4f (n %d / %d), one-sided permutation p = %.4f; need p < 0.10' % (dd, len(lo), len(hi), p7))]
    print('A extra: MAE L4345 model %.4f; median AE pooled %.4f' % (np.abs(y - L4345(g, s)).mean(), float(np.median(ep))))
else:
    print('band A VOID (quality gate)')
if len(B) >= 40:
    g, s, y = arrays(B)
    b4 = float((y - L4345(g, s)).mean())
    el, eg2 = np.abs(y - B_low(g, s)), np.abs(y - B_gc(g, s)); p5 = signflip_p(el - eg2)
    pr, p6 = partial_spearman(s, y, g)
    T += [('P4', b4 <= -0.8, 'B: mean bias of the L4345 model = %+.4f; need <= -0.80' % b4),
          ('P5', el.mean() < eg2.mean() and p5 < 0.05, 'B: MAE GC+lnS %.4f vs GC-only %.4f, one-sided sign-flip p = %.4f; need lower and p < 0.05' % (el.mean(), eg2.mean(), p5)),
          ('P6', pr > 0 and p6 < 0.05, 'B: partial Spearman(S, rate | GC) = %+.3f, one-sided permutation p = %.4f; need > 0 and p < 0.05' % (pr, p6))]
    print('B extra: GC range %.3f-%.3f; S range %.1f-%.1f; bias B_low %+.4f' % (g.min(), g.max(), s.min(), s.max(), float((y - B_low(g, s)).mean())))
else:
    print('band B VOID (quality gate)')
T.sort()
for q, ok, msg in T: print('%s: %s -> %s' % (q, msg, 'PASS' if ok else 'FAIL'))
print('TOTAL %d of %d graded (7 pre-registered)' % (sum(ok for _, ok, _ in T), len(T)))
