#!/usr/bin/env python3
"""DCF L4337 frozen runner: for each map in selection.json run dcf_matchedref_L4337.py with that map's matched
reference. Gary NOMEREMORTAL Mason. MIT.
Usage: python3 -I dcf_run_L4337.py GTF TCELL_REF_PEAKS TCELL_REF_CHIAPET SELECTION.json DOWNLOAD_DIR WORKDIR"""
import json, os, subprocess, sys
GTF, TP, TC, SEL, DL, W = sys.argv[1:7]
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'dcf_matchedref_L4337.py')
for c in json.load(open(SEL))['chosen']:
    print('######## REFERENCE', c['ref_term'], c['ref_exp'], c['ref_loops']['accession'], c['ref_peaks']['accession'], flush=True)
    out = subprocess.run([sys.executable, '-I', H, GTF, TP, TC,
                          os.path.join(DL, c['ref_peaks']['accession'], c['ref_peaks']['accession'] + '.bed.gz'),
                          os.path.join(DL, c['ref_loops']['accession'], c['ref_loops']['accession'] + '.bedpe.gz'),
                          os.path.join(W, c['accession']),
                          os.path.join(DL, c['accession'], c['accession'] + '.bedpe.gz')], capture_output=True, text=True)
    print(out.stdout, end=''); print(out.stderr, end='', file=sys.stderr)
