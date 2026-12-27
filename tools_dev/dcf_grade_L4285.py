"""dcf_grade_L4285.py - grader for L4285. Reads only the raw harness output."""
import sys, json
d = json.load(open(sys.argv[1])); rows = d['rows']
def allrows(f): return [r['tag'] for r in rows if not f(r)]
w1 = allrows(lambda r: r['enrich_25'] is not None and r['enrich_25'] > 2.0)
w2 = allrows(lambda r: r['median_sw'] is not None and r['median_sw'] < r['median_rand'])
w3 = allrows(lambda r: r['frac_sw_25'] is not None and r['frac_sw_25'] >= 0.25)
w4 = allrows(lambda r: r['enrich_25_pred'] is not None and r['enrich_25_pred'] > 2.0)
tot = 0
for k, bad, why in [('W1', w1, 'enrichment at 25 bp > 2.0 (annotated boundaries)'),
                    ('W2', w2, 'median switch distance < median random'),
                    ('W3', w3, 'at least 25% of switches within 25 bp'),
                    ('W4', w4, 'enrichment at 25 bp > 2.0 on PREDICTED boundaries')]:
    ok = (not bad) and len(rows) > 0
    print('%s: %s -> %s%s' % (k, why, 'PASS' if ok else 'FAIL',
                              '' if ok else '  (failed on: %s)' % (bad or 'no rows')))
    tot += ok
print('TOTAL %d of 4' % tot)
for r in rows:
    print('  %-28s GC %.3f  %5d sw  %6.1f/Mb  enrich(ann) %-6s enrich(pred) %-6s  median %s vs %s  masked %.3f'
          % (r['tag'], r['gc'], r['switches'], r['per_Mb'], r['enrich_25'], r['enrich_25_pred'],
             r['median_sw'], r['median_rand'], r['genome_frac_masked_25']))
