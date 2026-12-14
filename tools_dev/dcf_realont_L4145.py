#!/usr/bin/env python3
# DCF L4145 harness - real Oxford Nanopore R10.4.1 long-read-only assemblies vs their reference genomes.
# Gary NOMEREMORTAL Mason. MIT. Not for medical use.
# Usage: python3 -I dcf_realont_L4145.py REFERENCE.gb ASSEMBLY.fasta WORKDIR
# Truth = indels and substitutions of the assembly's main contig against the reference (minimap2 via mappy, asm5, cs tag).
import sys, os, io, re, contextlib, importlib.util, numpy as np, mappy
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import dcf_longread_L4041 as M
s = importlib.util.spec_from_file_location('g', os.path.join(H, '..', 'dcf_genefinder_mobile.py')); g = importlib.util.module_from_spec(s); s.loader.exec_module(g)
ref_gb, asm_fa, W = sys.argv[1], sys.argv[2], sys.argv[3]; os.makedirs(W, exist_ok=True)
head, feat, ref = M.split_gb(open(ref_gb).read())
def fasta(p):
    import gzip
    op = gzip.open if p.endswith('.gz') else open
    out, name, buf = {}, None, []
    for l in op(p, 'rt'):
        if l.startswith('>'):
            if name: out[name] = ''.join(buf).upper()
            name, buf = l[1:].split()[0], []
        else: buf.append(l.strip())
    if name: out[name] = ''.join(buf).upper()
    return out
C = fasta(asm_fa); cname = max(C, key=lambda k: len(C[k])); A = C[cname]
rc = lambda x: x[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
al = mappy.Aligner(seq=ref, preset='asm5', extra_flags=0)
def hits(q): return [h for h in al.map(q, cs=True) if h.is_primary or True]
H0 = sorted(hits(A), key=lambda h: -h.mlen)
if not H0: print('VOID no alignment'); sys.exit()
if H0[0].strand == -1: A = rc(A); H0 = sorted(hits(A), key=lambda h: -h.mlen)
first = min(H0[:4], key=lambda h: h.r_st)                       # rotate so reference position 0 ~ assembly position 0
shift = (first.q_st - first.r_st) % len(A); A = A[shift:] + A[:shift]
H1 = sorted(hits(A), key=lambda h: -h.mlen); h = H1[0]
newidx = np.full(len(ref) + 1, -1, dtype=np.int64); ins, dels, subs = [], [], 0
r, q = h.r_st, h.q_st
for op, val in re.findall(r'([:*+\-~])([0-9a-z]+)', h.cs):
    if op == ':':
        n = int(val); newidx[r:r + n] = np.arange(q, q + n); r += n; q += n
    elif op == '*':
        newidx[r] = q; r += 1; q += 1; subs += 1
    elif op == '+':
        ins.append((q, len(val))); q += len(val)
    elif op == '-':
        newidx[r:r + len(val)] = q; dels.append((q, len(val))); r += len(val)
# fill unaligned reference positions by nearest mapped position
idx = np.where(newidx >= 0)[0]; newidx = np.interp(np.arange(len(ref) + 1), idx, newidx[idx]).astype(np.int64)
cov = (h.r_en - h.r_st) / len(ref); ident = h.mlen / max(h.blen, 1)
truth = sorted([(p, 'extra base') for p, l in ins if l <= 3] + [(p, 'missing base') for p, l in dels if l <= 3]); tp = np.array([p for p, _ in truth])
Mb = len(A) / 1e6
print('DCF L4145 tool output - ref %s (%d bp) asm %s contig %s (%d bp, %d contigs)' % (head.split()[1], len(ref), os.path.basename(asm_fa), cname, len(A), len(C)))
print('ALIGN coverage %.4f identity %.6f indels %d (extra %d, missing %d) per_Mb %.2f subs %d' % (cov, ident, len(truth), len(ins), len(dels), len(truth) / Mb, subs), flush=True)
p = os.path.join(W, 'asm'); M.write_gb(p + '.gb', 'X', head, M.lift_features(feat, newidx), A)
M.write_gb(os.path.join(W, 'ref.gb'), 'X', head, feat, ref)
def call(gb, out, draft=False):
    b = io.StringIO(); g.CORRECT = draft
    with contextlib.redirect_stdout(b):
        g.main(gb, 'auto', out); rows = g.draft_frameshifts(gb, out) if draft else []
    return re.search(r'genetic code table (\d+)', b.getvalue()).group(1), M.grade(gb, out), rows
tr, fr, _ = call(os.path.join(W, 'ref.gb'), os.path.join(W, 'ref.gff3'))
ta, fa, rows = call(p + '.gb', p + '.gff3', draft=True)
sw = np.array(sorted(r[0] for r in rows))
if len(sw) and len(tp):
    prec = float(np.mean([np.min(np.abs(tp - x)) <= 30 for x in sw])); rec = float(np.mean([np.min(np.abs(sw - t)) <= 30 for t in tp]))
    ok = n = 0
    for pos, sd, sh, hp in rows:
        j = int(np.argmin(np.abs(tp - pos)))
        if abs(tp[j] - pos) <= 30: n += 1; ok += truth[j][1] == ('extra base' if sh == 1 else 'missing base')
    dr = ok / max(n, 1)
else: prec = rec = dr = float('nan')
Cs = ''.join(l.strip() for l in open(p + '_draft_corrected.fasta') if not l.startswith('>')); M.write_gb(p + '_c.gb', 'X', head, M.lift_features(feat, newidx), Cs)
tc, fc, _ = call(p + '_c.gb', p + '_c.gff3')
print('RUN indels_per_Mb %.2f ref_table %s ref_found %.2f asm_table %s asm_found %.2f asm_correct %.2f switches %d switches_per_Mb %.1f precision %.4f recall %.4f direction_right %.4f corr_table %s corr_found %.2f'
      % (len(truth) / Mb, tr, fr[0], ta, fa[0], fa[1], len(sw), len(sw) / Mb, prec, rec, dr, tc, fc[0]))
print('END')
