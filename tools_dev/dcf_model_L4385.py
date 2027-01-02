"""dcf_model_L4385.py - DCF L4385 harness (leads E107 pooled refit, E106 low-edge variance, E104 S below GC 0.5).

Selection: tools_dev/dcf_select_v2.py (genus aliases, species check, seen-accession skip), hash-checked. Measurement:
ident(), genus_seen(), analyse() imported unmodified from the frozen L4305 harness, hash-checked.
No organism name appears in this file.
Bands (reported GC): gc_rich 63.0-76.0 (45 genomes), at_mid 28.0-50.0 (65 genomes). A genome whose genus was
already taken in the other band is dropped, not swapped.

Gary NOMEREMORTAL Mason. Not for medical use.
Usage: python3 -I dcf_model_L4385.py WORKDIR OUT.json
"""
import hashlib, json, os, re, sys, time
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev')
sys.path.insert(0, '/home/claude/dcf-genefinder')
T = '/home/claude/dcf-genefinder/tools_dev/'
for f, h in (('dcf_bands_L4305.py', '514971e71e11f8dc676e5cc8c80a4807d56bd4e697b6464d7271eac7054b07de'),
             ('dcf_select_v2.py', '631906adb50eee31b9f19aa7bef6b50a77b9d78089f853fac4a92a700b385107')):
    assert hashlib.sha256(open(T + f, 'rb').read()).hexdigest() == h, f + ' changed - abort'

import dcf_bands_L4305 as M
import dcf_select_v2 as S

PLAN = (('gc_rich', (63.0, 76.0), 45), ('at_mid', (28.0, 50.0), 65))


def _resolve(acc):
    time.sleep(0.5)
    try:
        return S.resolve_sequence_accession(acc)
    except Exception:
        return None


def _genus(defn):
    return re.sub(r'^DEFINITION\s+', '', defn).split()[0].lower()


if __name__ == '__main__':
    wd = sys.argv[1]; os.makedirs(wd, exist_ok=True)
    rows, dropped, log = [], [], {}
    cands = S.scan_candidates(log)
    picked = {}
    for band, rng, n in PLAN:
        picked.update(S.select_checked(cands, {band: rng}, n, log, resolver=_resolve))
    json.dump({'selection_log': log, 'selected': picked}, open(os.path.join(wd, 'selection.json'), 'w'), indent=1)
    print('SELECTION', json.dumps(log), flush=True)
    taken = {}
    for band, _, _ in PLAN:
        for c in picked[band]:
            acc = c['accession']; sa = c.get('seq_accession')
            if not sa:
                dropped.append([acc, 'no assembled-molecule accession']); continue
            gdir = os.path.join(wd, 'dl_' + sa.replace('.', '_')); os.makedirs(gdir, exist_ok=True)
            p = os.path.join(gdir, 'genome.gb')
            try:
                S.efetch_acc(sa, p); time.sleep(1.5)
            except Exception as e:
                dropped.append([acc, 'efetch %s failed: %s' % (sa, e)]); continue
            info = M.ident(p)
            if info is None:
                dropped.append([acc, '%s failed content checks' % sa]); continue
            seen, g = M.genus_seen(info['definition'])
            if seen:
                dropped.append([acc, 'genus %s is SEEN - dropped, not swapped' % g]); continue
            gl = _genus(info['definition'])
            if gl in taken and taken[gl] != band:
                dropped.append([acc, 'genus %s already taken in band %s - dropped, not swapped' % (g, taken[gl])]); continue
            taken[gl] = band
            r = M.analyse(info, gdir, sa.replace('.', '_'))
            r['assembly'] = acc; r['seq_accession'] = sa
            r['api_gc_percent'] = c['gc_percent']; r['sel_band'] = band
            rows.append(r)
            print(json.dumps(r), flush=True)
            for f in ('genome.gb', sa.replace('.', '_') + '.fasta'):
                try: os.remove(os.path.join(gdir, f))
                except Exception: pass
    json.dump({'rows': rows, 'dropped': dropped, 'selection_log': log}, open(sys.argv[2], 'w'), indent=1)
    print('dropped:', json.dumps(dropped))
