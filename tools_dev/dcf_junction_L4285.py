"""dcf_junction_L4285.py - DCF L4285 harness (lead E73): do --draft frame switches concentrate at gene
boundaries, and does masking on PREDICTED boundaries work as well as on annotated ones?
Gary NOMEREMORTAL Mason. Genomes identified by content, never by file name."""
import re, sys, os, json, random, bisect, subprocess, glob
GF = '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'
def load(gb):
    txt = open(gb, encoding='utf-8', errors='replace').read()
    seq = ''.join(re.findall(r'[acgtn]', txt.split('ORIGIN')[-1])).upper()
    assert len(seq) > 100000, 'sequence too short to be a finished genome: %d' % len(seq)
    bnd = set()
    for m in re.finditer(r'\n     CDS             (\S+)', txt):
        for a, b in re.findall(r'(\d+)\.\.(\d+)', m.group(1)):
            bnd.add(int(a)); bnd.add(int(b))
    assert len(bnd) > 200, 'too few CDS boundaries to grade: %d' % len(bnd)
    loc = re.search(r'^LOCUS.*$', txt, re.M).group(0).strip()
    dfn = re.search(r'^DEFINITION.*$', txt, re.M).group(0).strip()
    gc = (seq.count('G') + seq.count('C')) / len(seq)
    return seq, sorted(bnd), loc, dfn, gc
def nearest(B, p):
    assert B, 'no boundaries'
    i = bisect.bisect_left(B, p)
    c = [abs(p - B[j]) for j in (i - 1, i, i + 1) if 0 <= j < len(B)]
    return min(c)
def masked_fraction(B, N, t):
    iv = []
    for b in B:
        lo, hi = max(1, b - t), min(N, b + t)
        if iv and lo <= iv[-1][1] + 1: iv[-1] = (iv[-1][0], max(iv[-1][1], hi))
        else: iv.append((lo, hi))
    return sum(h - l + 1 for l, h in iv) / N
def run_one(gb, wd, tag):
    seq, B, loc, dfn, gc = load(gb)
    N = len(seq)
    fa = os.path.join(wd, tag + '.fasta')
    open(fa, 'w').write('>%s\n' % tag + '\n'.join(seq[i:i+70] for i in range(0, N, 70)) + '\n')
    cwd = os.path.join(wd, tag + '_out'); os.makedirs(cwd, exist_ok=True)
    out = subprocess.run([sys.executable, '-I', GF, fa, '--draft'],
                         capture_output=True, text=True, timeout=7200, cwd=cwd).stdout
    fsf = os.path.join(cwd, 'pred_draft_frameshifts.txt')
    sw = [int(l.split()[0]) for l in open(fsf)
          if not l.startswith('#') and l.split() and l.split()[0].isdigit()]
    # predicted gene boundaries, from the finder's own GFF3 - no annotation used
    P = set()
    for l in open(os.path.join(cwd, 'pred.gff3')):
        if l.startswith('#'): continue
        f = l.split('\t')
        if len(f) > 4 and f[3].isdigit(): P.add(int(f[3])); P.add(int(f[4]))
    P = sorted(P)
    rng = random.Random(11)
    rnd = [rng.randrange(1, N + 1) for _ in range(50000)]
    ds = [nearest(B, p) for p in sw]; dn = [nearest(B, p) for p in rnd]
    dsp = [nearest(P, p) for p in sw] if P else []
    dnp = [nearest(P, p) for p in rnd] if P else []
    fr = lambda v, t: (sum(1 for x in v if x <= t) / len(v)) if v else None
    med = lambda v: sorted(v)[len(v) // 2] if v else None
    return {'tag': tag, 'locus': loc[:100], 'definition': dfn[:100], 'bp': N, 'gc': round(gc, 4),
            'annotated_boundaries': len(B), 'predicted_boundaries': len(P),
            'switches': len(sw), 'per_Mb': round(len(sw) / N * 1e6, 1),
            'frac_sw_25': fr(ds, 25), 'frac_rand_25': fr(dn, 25),
            'enrich_25': round(fr(ds, 25) / fr(dn, 25), 3) if fr(dn, 25) else None,
            'median_sw': med(ds), 'median_rand': med(dn),
            'frac_sw_25_pred': fr(dsp, 25), 'frac_rand_25_pred': fr(dnp, 25),
            'enrich_25_pred': round(fr(dsp, 25) / fr(dnp, 25), 3) if dnp and fr(dnp, 25) else None,
            'genome_frac_masked_25': round(masked_fraction(B, N, 25), 4)}
if __name__ == '__main__':
    wd = sys.argv[1]; rows = []
    for gb in sorted(glob.glob(os.path.join(wd, '*.gb'))):
        tag = os.path.basename(gb)[:-3]
        r = run_one(gb, wd, tag); rows.append(r)
        print(json.dumps(r), flush=True)
    json.dump({'rows': rows}, open(sys.argv[2], 'w'), indent=1)
