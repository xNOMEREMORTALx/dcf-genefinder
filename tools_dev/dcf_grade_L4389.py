"""dcf_grade_L4389.py - grader for L4389 (E104b, E110). Gary NOMEREMORTAL Mason. MIT.
Usage: python3 -I dcf_grade_L4389.py rounds_out/L4389_tool_output.txt
rate = sw_per_1000_runs, S = phase_S, GC = measured GC fraction; errors on the ln(rate) scale.
Frozen models (development fits on seen rounds; see PREREGISTERED_L4389):
  B2_low (114 seen genomes, GC < 0.50: L4305, L4329, L4333, L4385): ln r = -4.3367 + 5.6784 GC + 0.7634 ln S
  B2_gc  (same 114): ln r = -1.2602 + 4.8169 GC
  A_pool (L4385, 148 GC-rich genomes): ln r = -0.6733 + 0.2476 GC + 0.7234 ln S
  A_gc   (L4385, same 148): ln r = -0.3121 + 4.5410 GC"""
import sys, json
import numpy as np

def B2_low(g, s): return -4.3367 + 5.6784 * g + 0.7634 * np.log(s)
def B2_gc(g, s): return -1.2602 + 4.8169 * g
def A_pool(g, s): return -0.6733 + 0.2476 * g + 0.7234 * np.log(s)
def A_gc(g, s): return -0.3121 + 4.5410 * g

def ranks(a):
    a = np.asarray(a, float); o = np.argsort(a, kind='mergesort'); r = np.empty(len(a)); r[o] = np.arange(len(a))
    for v in np.unique(a):
        m = a == v
        if m.sum() > 1: r[m] = r[m].mean()
    return r

def signflip_p(d, reps=20000, seed=4389):
    d = np.asarray(d); obs = d.mean(); rng = np.random.default_rng(seed)
    null = np.array([(d * rng.choice((-1, 1), len(d))).mean() for _ in range(reps)])
    return float((np.sum(null <= obs) + 1) / (reps + 1))

def resid(y, x):
    A = np.c_[np.ones(len(x)), x]; return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]

def partial_spearman(s, y, g, reps=20000, seed=4389):
    rs, ry = resid(ranks(s), ranks(g)), resid(ranks(y), ranks(g))
    r = float(np.corrcoef(rs, ry)[0, 1]); rng = np.random.default_rng(seed)
    null = np.array([np.corrcoef(rng.permutation(rs), ry)[0, 1] for _ in range(reps)])
    return r, float((np.sum(null >= r) + 1) / (reps + 1))

def arrays(rows):
    return (np.array([r['gc'] for r in rows]), np.array([r['phase_S'] for r in rows]),
            np.log([r['sw_per_1000_runs'] for r in rows]))

d = json.load(open(sys.argv[1]))
rows = [r for r in (d['rows'] if isinstance(d, dict) else d) if r.get('phase_S') and r.get('sw_per_1000_runs')]
B = [r for r in rows if r['sel_band'] == 'at_mid' and 0.25 <= r['gc'] < 0.50]
P = [r for r in rows if r['sel_band'] == 'planct' and 0.60 <= r['gc'] <= 0.76]
print('scored: band B n = %d (gate >= 40), planctomycetes n = %d (gate >= 12)' % (len(B), len(P)))
T = []
if len(B) >= 40:
    g, s, y = arrays(B)
    el, eg = np.abs(y - B2_low(g, s)), np.abs(y - B2_gc(g, s)); p1 = signflip_p(el - eg)
    pr, p2 = partial_spearman(s, y, g); bias = float((y - B2_low(g, s)).mean())
    T += [('P1', el.mean() < eg.mean() and p1 < 0.05, 'B: MAE B2_low %.4f vs B2_gc %.4f, one-sided sign-flip p = %.4f; need lower and p < 0.05' % (el.mean(), eg.mean(), p1)),
          ('P2', pr > 0 and p2 < 0.05, 'B: partial Spearman(S, rate | GC) = %+.3f, one-sided permutation p = %.4f; need > 0 and p < 0.05' % (pr, p2)),
          ('P3', abs(bias) <= 0.15 and el.mean() <= 0.36, 'B: B2_low bias %+.4f (need |bias| <= 0.15), MAE %.4f (need <= 0.36)' % (bias, el.mean()))]
    print('B extra: GC %.3f-%.3f, S %.1f-%.1f, rho(GC,S) %+.3f' % (g.min(), g.max(), s.min(), s.max(), float(np.corrcoef(ranks(g), ranks(s))[0, 1])))
else:
    print('band B VOID (quality gate)')
if len(P) >= 12:
    g, s, y = arrays(P)
    e = y - A_pool(g, s); eg = np.abs(y - A_gc(g, s))
    T += [('P4', e.mean() < -0.20, 'planctomycetes: mean bias (observed - A_pool) = %+.4f; need < -0.20' % e.mean()),
          ('P5', np.mean(e < 0) >= 0.70, 'planctomycetes: share below A_pool prediction = %.3f; need >= 0.70' % np.mean(e < 0)),
          ('P6', eg.mean() < np.abs(e).mean(), 'planctomycetes: MAE A_gc %.4f vs A_pool %.4f; need A_gc lower' % (eg.mean(), np.abs(e).mean()))]
    print('planct extra: GC %.3f-%.3f, S %.1f-%.1f, A_gc bias %+.4f' % (g.min(), g.max(), s.min(), s.max(), float((y - A_gc(g, s)).mean())))
else:
    print('planctomycete band VOID (quality gate)')
T.sort()
for q, ok, msg in T: print('%s: %s -> %s' % (q, msg, 'PASS' if ok else 'FAIL'))
print('TOTAL %d of %d graded (6 pre-registered)' % (sum(ok for _, ok, _ in T), len(T)))
