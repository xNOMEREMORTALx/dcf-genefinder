# dev only: frameshift-aware Viterbi over self-trained coding scores (states: N, C0, C1, C2; frame switch at a cost)
import sys, re, time, os
LMIN = int(os.environ.get('LMIN', '0'))
import sys, importlib.util, numpy as np
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev'); import dcf_longread_L4041 as M
spec = importlib.util.spec_from_file_location('gf', '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'); gf = importlib.util.module_from_spec(spec); spec.loader.exec_module(gf)
def strand_scores(S, LC, LN, Aq):
    n = len(Aq); prev = np.roll(Aq, 1); t = np.zeros((3, n))
    for f in range(3):
        kk = (np.arange(n) - f) % 3; t[f] = LC[kk, prev, Aq] - LN[prev, Aq]
    t[:, 0] = 0
    st = np.zeros(n, bool); s = S
    for m in re.finditer(r'(?=(TAA|TAG|TGA))', s): st[m.start() + 2] = True
    return t, st
def viterbi(t, st, ENTER, FS, scale=1.0, hp=None, FSO=None):
    n = t.shape[1]; NEG = -1e18
    tl = (t * scale).tolist(); stl = st.tolist(); fsl = (np.where(hp, FS, FSO) if hp is not None else np.full(n, FS)).tolist()
    v = [0.0, NEG, NEG, NEG]; bp = [bytearray(n) for _ in range(4)]
    t0, t1, t2 = tl
    for i in range(n):
        vN, a0, a1, a2 = v
        # leaving coding at a stop codon end is free; leaving elsewhere not allowed (genes end at stops)
        sti = stl[i]; ph = i % 3; FSi = fsl[i]
        e0 = sti and ph == 2; e1 = sti and ph == 0; e2 = sti and ph == 1   # frame f: codon ends where (i-f)%3==2
        best = vN; b = 0
        if e0 and a0 > best: best = a0; b = 1
        if e1 and a1 > best: best = a1; b = 2
        if e2 and a2 > best: best = a2; b = 3
        nN = best; bp[0][i] = b
        nv = []
        for f, (af, tf, ef) in enumerate(((a0, t0, e0), (a1, t1, e1), (a2, t2, e2))):
            stay = af if not ef else NEG
            bb = f + 1; best = stay
            x = vN + ENTER
            if x > best: best = x; bb = 0
            for g, ag, eg in ((0, a0, e0), (1, a1, e1), (2, a2, e2)):
                if g != f and not eg:
                    y = ag + FSi
                    if y > best: best = y; bb = g + 1
            nv.append(best + tf[i]); bp[f + 1][i] = bb
        v = [nN] + nv
    # traceback
    s = int(np.argmax(v)); runs = []; cur = s; end = n
    for i in range(n - 1, -1, -1):
        p = bp[s][i]
        if p != s: runs.append((i, end, s)); end = i
        s = p
    runs.append((0, end, s)); runs = runs[::-1]          # (start, end, state) in forward order
    path_sw = []
    for (a1, b1, s1), (a2, b2, s2) in zip(runs, runs[1:]):
        if s1 >= 1 and s2 >= 1 and b1 - a1 >= LMIN and b2 - a2 >= LMIN: path_sw.append((a2, s1 - 1, s2 - 1))
    return path_sw
FEAT = []
def run(S, ENTER, FS, scale, FSO=None):
    L = len(S); R = gf.revcomp(S); AF, AR = gf.arr(S), gf.arr(R)
    kept, LC, LN, _ = gf.selftrain(S, R, AF, AR, gf.STOPS['11'], 300, 600)
    sw = []
    for strand, Sq, Aq in ((1, S, AF), (-1, R, AR)):
        t, st = strand_scores(Sq, LC, LN, Aq)
        hp = np.zeros(len(Sq), bool)
        for m in re.finditer(r'(A{3,}|C{3,}|G{3,}|T{3,})', Sq): hp[max(0, m.start() - 2):m.end() + 2] = True
        for i, f1, f2 in viterbi(t, st, ENTER, FS, scale, hp if FSO is not None else None, FSO):
            # features: nt from the switch to the next old-frame stop; nt back from the switch to the nearest new-frame start codon
            ds = next((j - i for j in range(i, min(i + 600, len(Sq) - 2)) if (j - f1) % 3 == 0 and Sq[j:j + 3] in ('TAA', 'TAG', 'TGA')), 600)
            dst = next((i - j for j in range(i, max(i - 300, 0), -1) if (j - f2) % 3 == 0 and Sq[j:j + 3] in ('ATG', 'GTG', 'TTG')), 300)
            FEAT.append((i if strand == 1 else L - i, ds, dst))
            sw.append(i if strand == 1 else L - i)
    return np.array(sorted(sw))
if __name__ == '__main__':
    gb, ENTER, FS, scale = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]); FSO = float(sys.argv[6]) if len(sys.argv) > 6 else None
    head, feat, seq = M.split_gb(open(gb).read())
    nat = run(seq, ENTER, FS, scale, FSO)    # switches in the unmutated genome (native: pseudogenes or model noise)
    print('native switches %d (per Mb %.0f)' % (len(nat), len(nat) / len(seq) * 1e6), flush=True)
    for e in [float(x) for x in sys.argv[5].split(',')]:
        t0 = time.time(); mseq, newidx, indels = M.mutate(seq, e, np.random.default_rng(4041))
        sw = run(mseq, ENTER, FS, scale, FSO); truth = np.array(sorted(p for p, _ in indels))
        if len(truth) and len(sw):
            prec = np.mean([np.min(np.abs(truth - p)) <= 30 for p in sw]); rec = np.mean([np.min(np.abs(sw - q)) <= 30 for q in truth])
        else: prec = rec = float('nan')
        natm = np.array(sorted(newidx[np.clip(nat, 0, len(newidx) - 1)]))
        new_sw = np.array([p for p in sw if not len(natm) or np.min(np.abs(natm - p)) > 30])
        prec_new = np.mean([np.min(np.abs(truth - p)) <= 30 for p in new_sw]) if len(new_sw) and len(truth) else float('nan')
        print('   non-native switches %d precision %.2f' % (len(new_sw), prec_new))
        print('FSO %s e %g ENTER %g FS %g scale %g switches %d (per Mb %.0f) precision %.2f recall %.3f indels %d  %.0fs' % (FSO, e, ENTER, FS, scale, len(sw), len(sw) / len(mseq) * 1e6, prec, rec, len(truth), time.time() - t0), flush=True)
