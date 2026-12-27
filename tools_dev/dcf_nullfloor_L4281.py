"""dcf_nullfloor_L4281.py - DCF L4281 harness: the false-positive floor of --draft frame-switch detection,
measured on composition-matched synthetic sequence containing ZERO inserted frame switches.
Gary NOMEREMORTAL Mason. Every switch reported here is a false positive by construction."""
import sys, os, json, re, subprocess, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen_null import make
GF = '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'
def one(gc, seed, nbp, workdir):
    fa = os.path.join(workdir, 'null_gc%d_s%d.fasta' % (round(gc * 100), seed))
    S = make(nbp, gc, seed)
    open(fa, 'w').write('>null\n' + '\n'.join(S[i:i + 70] for i in range(0, len(S), 70)) + '\n')
    real_gc = (S.count('G') + S.count('C')) / len(S)
    out = subprocess.run([sys.executable, '-I', GF, fa, '--draft', '-o',
                          os.path.join(workdir, 'p_%d_%d.gff3' % (round(gc * 100), seed))],
                         capture_output=True, text=True, timeout=1800).stdout
    m = re.search(r'draft mode: (\d+) frame switches \(([\d.]+) per Mb\)', out)
    g = re.search(r'predicted (\d+) genes', out)
    ph = re.search(r'codon-phase strength S = ([\d.]+)', out)
    return {'gc_target': gc, 'gc_real': round(real_gc, 4), 'seed': seed, 'bp': len(S),
            'switches': int(m.group(1)) if m else None,
            'per_Mb': float(m.group(2)) if m else None,
            'genes': int(g.group(1)) if g else None,
            'phase_S': float(ph.group(1)) if ph else None}
if __name__ == '__main__':
    nbp = 400000
    rows = []
    with tempfile.TemporaryDirectory() as wd:
        for gc in (0.30, 0.40, 0.50, 0.60, 0.70):
            for seed in (1, 2, 3):
                r = one(gc, seed, nbp, wd); rows.append(r)
                print(r['gc_target'], r['seed'], 'switches', r['switches'], 'per_Mb', r['per_Mb'],
                      'genes', r['genes'], 'S', r['phase_S'], flush=True)
    byg = {}
    for gc in (0.30, 0.40, 0.50, 0.60, 0.70):
        v = [r['per_Mb'] for r in rows if r['gc_target'] == gc and r['per_Mb'] is not None]
        byg[str(gc)] = {'mean_per_Mb': sum(v) / len(v) if v else None, 'values': v}
    json.dump({'bp_each': nbp, 'rows': rows, 'by_gc': byg}, open(sys.argv[1], 'w'), indent=1)
    print('by GC:', json.dumps(byg))
