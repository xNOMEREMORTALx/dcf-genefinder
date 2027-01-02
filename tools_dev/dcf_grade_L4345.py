"""dcf_grade_L4345.py - grader for L4345 (E103). Gary NOMEREMORTAL Mason. MIT.
Usage: python3 -I dcf_grade_L4345.py rounds_out/L4345_tool_output.txt
Frozen models, fitted on the 79 L4337 genomes with measured GC 0.63-0.76 (development data):
  GC + ln S : ln(rate) = -0.1542 + 0.5476*GC + 0.5655*ln(S)
  GC only   : ln(rate) =  0.1362 + 3.8896*GC
rate = sw_per_1000_runs, S = phase_S, GC = measured GC fraction."""
import sys, json, math
import numpy as np

BS = (-0.1542, 0.5476, 0.5655)
BG = (0.1362, 3.8896)
SD = 0.190

def ranks(a):
    a = np.asarray(a, float); o = np.argsort(a, kind='mergesort'); r = np.empty(len(a)); r[o] = np.arange(len(a))
    for v in np.unique(a):
        m = a == v
        if m.sum() > 1: r[m] = r[m].mean()
    return r

def spearman(a, b):
    x, y = ranks(a), ranks(b); x -= x.mean(); y -= y.mean()
    return float((x @ y) / math.sqrt((x @ x) * (y @ y)))

def signflip_p(d, reps=20000, seed=4345):
    """One-sided paired test that mean(d) < 0 (sign-flip permutation of the differences)."""
    d = np.asarray(d); obs = d.mean(); rng = np.random.default_rng(seed)
    null = np.array([(d * rng.choice((-1, 1), len(d))).mean() for _ in range(reps)])
    return float((np.sum(null <= obs) + 1) / (reps + 1))

d = json.load(open(sys.argv[1]))
rows = d['rows'] if isinstance(d, dict) else d
HI = [r for r in rows if 0.63 <= r['gc'] <= 0.76 and r.get('phase_S') and r.get('sw_per_1000_runs')]
out = [r for r in rows if not (0.63 <= r['gc'] <= 0.76)]
assert len(HI) >= 40, 'quality gate: fewer than 40 scored genomes -> round VOID (%d)' % len(HI)
y = np.log([r['sw_per_1000_runs'] for r in HI])
gc = np.array([r['gc'] for r in HI]); S = np.array([r['phase_S'] for r in HI])
ps = BS[0] + BS[1] * gc + BS[2] * np.log(S)
pg = BG[0] + BG[1] * gc
es, eg = np.abs(y - ps), np.abs(y - pg)
p1 = signflip_p(es - eg)
rho = spearman(ps, y)
bias = float((y - ps).mean())
cover = float(np.mean(es <= 2 * SD))
T = [
    ('P1', es.mean() < eg.mean() and p1 < 0.05, 'MAE GC+lnS %.4f vs GC-only %.4f, one-sided sign-flip p = %.4f; need lower and p < 0.05' % (es.mean(), eg.mean(), p1)),
    ('P2', rho >= 0.45, 'Spearman(predicted, observed) = %+.3f; need >= 0.45' % rho),
    ('P3', es.mean() <= 0.21, 'MAE GC+lnS = %.4f; need <= 0.21' % es.mean()),
    ('P4', abs(bias) <= 0.10, 'mean bias (observed - predicted) = %+.4f; need |bias| <= 0.10' % bias),
    ('P5', cover >= 0.85, 'share within +/-0.38 of prediction = %.3f; need >= 0.85' % cover),
]
print('scored n = %d; measured GC outside 0.63-0.76 (reported, not scored): %d' % (len(HI), len(out)))
for q, ok, msg in T: print('%s: %s -> %s' % (q, msg, 'PASS' if ok else 'FAIL'))
print('TOTAL %d of 5' % sum(ok for _, ok, _ in T))
print()
print('plain rho: GC %+.3f, S %+.3f; median AE GC+lnS %.4f, GC-only %.4f' % (spearman(gc, y), spearman(S, y), float(np.median(es)), float(np.median(eg))))
