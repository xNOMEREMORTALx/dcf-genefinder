#!/usr/bin/env python3
# DCF L4149 helper - turn a hybrid reference FASTA into a GenBank file whose CDS are the gene finder's own calls on it
# (v2.35, auto code), for use as REFERENCE.gb in dcf_realont_L4145.py. Gary NOMEREMORTAL Mason. MIT.
# Usage: python3 -I dcf_fa2gb_L4149.py REF.fasta OUT.gb
import sys, os, io, contextlib, importlib.util
H = os.path.dirname(os.path.abspath(__file__))
s = importlib.util.spec_from_file_location('g', os.path.join(H, '..', 'dcf_genefinder_mobile.py')); g = importlib.util.module_from_spec(s); s.loader.exec_module(g)
fa, out = sys.argv[1], sys.argv[2]
C, name, buf = {}, None, []
for l in open(fa):
    if l.startswith('>'):
        if name: C[name] = ''.join(buf).upper()
        name, buf = l[1:].split()[0], []
    else: buf.append(l.strip())
if name: C[name] = ''.join(buf).upper()
k = max(C, key=lambda x: len(C[x])); S = C[k]; tag = os.path.splitext(os.path.basename(fa))[0]
tmp = out + '.tmp.fasta'; open(tmp, 'w').write('>%s\n%s\n' % (tag, S))
with contextlib.redirect_stdout(io.StringIO()): g.main(tmp, 'auto', out + '.tmp.gff3')
lines = []
for l in open(out + '.tmp.gff3'):
    if l.startswith('#'): continue
    f = l.split('\t')
    if len(f) > 6 and f[2] == 'CDS':
        loc = '%s..%s' % (f[3], f[4]); lines.append('     CDS             ' + (loc if f[6] == '+' else 'complement(%s)' % loc))
head = 'LOCUS       %s %d bp    DNA     circular BCT\nDEFINITION  %s hybrid reference (longest contig), CDS = DCF v2.35 calls\nACCESSION   %s\nVERSION     %s' % (tag, len(S), tag, tag, tag)
with open(out, 'w') as fh:
    fh.write(head + '\nFEATURES             Location/Qualifiers\n' + '\n'.join(lines) + '\nORIGIN\n')
    s2 = S.lower()
    for i in range(0, len(s2), 60): fh.write('%9d %s\n' % (i + 1, ' '.join(s2[i + j:i + j + 10] for j in range(0, 60, 10))))
    fh.write('//\n')
for x in (tmp, out + '.tmp.gff3'): os.remove(x)
print('wrote %s: contig %s, %d bp, %d CDS' % (out, k, len(S), len(lines)))
