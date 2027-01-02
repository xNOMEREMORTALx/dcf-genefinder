"""dcf_grade_L4393.py - grader for L4393 (E110b). Gary NOMEREMORTAL Mason. MIT.
Usage: python3 -I dcf_grade_L4393.py rounds_out/L4393_tool_output.txt
Residual = ln(rate) - control prediction. Frozen control model (331 seen non-planctomycete genomes, measured GC 0.45-0.76):
  C_gs: ln r = -3.101 + 5.7422 GC + 0.4348 ln S     (C_gc: ln r = -2.5604 + 7.8431 GC, reported only)"""
import sys, json
import numpy as np

def C_gs(g, s): return -3.101 + 5.7422 * g + 0.4348 * np.log(s)
def C_gc(g, s): return -2.5604 + 7.8431 * g

def perm_lower(a, b, reps=20000, seed=4393):
    obs = a.mean() - b.mean(); z = np.r_[a, b]; rng = np.random.default_rng(seed); k = len(a); c = 0
    for _ in range(reps):
        p = rng.permutation(z); c += (p[:k].mean() - p[k:].mean()) <= obs
    return float(obs), float((c + 1) / (reps + 1))

def res(rows, f):
    g = np.array([r['gc'] for r in rows]); s = np.array([r['phase_S'] for r in rows])
    return np.log([r['sw_per_1000_runs'] for r in rows]) - f(g, s)

d = json.load(open(sys.argv[1]))
rows = [r for r in d['rows'] if r.get('phase_S') and r.get('sw_per_1000_runs') and 0.45 <= r['gc'] <= 0.76]
P = [r for r in rows if r['sel_band'] == 'planct']; C = [r for r in rows if r['sel_band'] == 'ctrl']
print('scored: planctomycetes n = %d (gate >= 10), controls n = %d (gate >= 20)' % (len(P), len(C)))
if len(P) < 10 or len(C) < 20:
    print('ROUND VOID (quality gate)'); sys.exit()
ep, ec = res(P, C_gs), res(C, C_gs)
dd, p3 = perm_lower(ep, ec)
T = [('P1', ep.mean() < -0.25, 'planctomycete mean residual vs control model = %+.4f; need < -0.25' % ep.mean()),
     ('P2', np.mean(ep < 0) >= 0.75, 'share of planctomycetes below the control model = %.3f; need >= 0.75' % np.mean(ep < 0)),
     ('P3', dd < -0.25 and p3 < 0.05, 'planctomycete minus blind-control mean residual = %+.4f, one-sided permutation p = %.4f; need < -0.25 and p < 0.05' % (dd, p3)),
     ('P4', abs(ec.mean()) <= 0.15, 'blind-control mean residual = %+.4f; need |.| <= 0.15' % ec.mean())]
for q, ok, msg in T: print('%s: %s -> %s' % (q, msg, 'PASS' if ok else 'FAIL'))
print('TOTAL %d of 4' % sum(ok for _, ok, _ in T))
print()
print('extra: C_gc residuals planct %+.4f, controls %+.4f; planct GC %.3f-%.3f; control GC %.3f-%.3f' % (
    res(P, C_gc).mean(), res(C, C_gc).mean(), min(r['gc'] for r in P), max(r['gc'] for r in P), min(r['gc'] for r in C), max(r['gc'] for r in C)))
