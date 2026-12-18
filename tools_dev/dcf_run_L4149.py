#!/usr/bin/env python3
# DCF L4149 driver - runs the frozen L4145 harness on every (reference, long-read-only assembly) pair of the 12 E. coli isolates.
# Gary NOMEREMORTAL Mason. MIT. Not for medical use. Adds no scoring logic: each pair is handed unchanged to dcf_realont_L4145.py.
# Usage: python3 -I dcf_run_L4149.py REFGB_DIR ASM_ROOT OUT_DIR WORK_DIR DEPTH [DEPTH ...]
# Assemblies: ASM_ROOT/<depth>/<isolate>_BSA_<pos|neg>.fasta ; reference: REFGB_DIR/<isolate>.gb (from dcf_fa2gb_L4149.py).
# Output per pair: OUT_DIR/L4149_<depth>_<isolate>_BSA_<pos|neg>.txt ; manifest (content md5, length, contigs, GC) in OUT_DIR/L4149_manifest.tsv
import sys, os, re, hashlib, subprocess
H = os.path.dirname(os.path.abspath(__file__))
refd, root, out, work = sys.argv[1:5]; depths = sys.argv[5:]
os.makedirs(out, exist_ok=True)
man = os.path.join(out, 'L4149_manifest.tsv')
seen = set(l.split('\t')[0] for l in open(man)) if os.path.exists(man) else set()
def info(p):
    h = hashlib.md5(); n = gc = c = 0
    for l in open(p, 'rb'):
        h.update(l)
        if l.startswith(b'>'): c += 1
        else: s = l.strip().upper(); n += len(s); gc += s.count(b'G') + s.count(b'C')
    return h.hexdigest(), n, c, gc / max(n, 1)
for d in depths:
    for f in sorted(os.listdir(os.path.join(root, d))):
        m = re.match(r'^(.+)_BSA_(pos|neg)\.fasta$', f)
        if not m or f.startswith('._'): continue
        iso, var = m.group(1), m.group(2); asm = os.path.join(root, d, f)
        tag = 'L4149_%s_%s_BSA_%s' % (d, iso, var); of = os.path.join(out, tag + '.txt')
        if os.path.exists(of) and 'END' in open(of).read(): continue
        md, n, c, gc = info(asm)
        if tag not in seen: open(man, 'a').write('%s\t%s\t%d\t%d\t%.4f\n' % (tag, md, n, c, gc))
        r = subprocess.run([sys.executable, '-I', os.path.join(H, 'dcf_realont_L4145.py'), os.path.join(refd, iso + '.gb'), asm, os.path.join(work, tag)], capture_output=True, text=True)
        open(of, 'w').write(r.stdout + ('' if r.returncode == 0 else '\nERROR rc=%d\n%s' % (r.returncode, r.stderr[-800:])))
        print(tag, 'done', flush=True)
