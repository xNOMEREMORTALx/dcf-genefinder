"""dcf_grade_L4281.py - grader for L4281. Reads only the raw harness output."""
import sys, json
d = json.load(open(sys.argv[1])); bg = d['by_gc']
means = {k: v['mean_per_Mb'] for k, v in bg.items()}
n1 = any(m is not None and m > 0 for m in means.values())
n2 = means.get('0.7') is not None and means.get('0.3') is not None and means['0.7'] > means['0.3']
over = [k for k, m in means.items() if m is not None and m >= 105]
n3 = not over
for k, ok, why in [('N1', n1, f"means per Mb by GC: {means}"),
                   ('N2', n2, f"GC 0.70 mean {means.get('0.7')} vs GC 0.30 mean {means.get('0.3')}"),
                   ('N3', n3, f"GC levels at or above 105 per Mb: {over if over else 'none'}")]:
    print(f"{k}: {why} -> {'PASS' if ok else 'FAIL'}")
print(f"TOTAL {n1+n2+n3} of 3")
