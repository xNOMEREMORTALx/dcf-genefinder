"""dcf_model_L4345.py - DCF L4345 harness (lead E103: frozen GC + ln S switch-rate model on new GC-rich genomes).

Selection: tools_dev/dcf_select_v2.py (E100: genus aliases, species check, seen-accession skip), hash-checked. Measurement: ident(), genus_seen(), analyse()
imported unmodified from the frozen L4305 harness, hash-checked. No organism name appears in this file.
Band: GC-rich (reported GC 63.0-76.0), 80 genomes.

Gary NOMEREMORTAL Mason. Not for medical use.
"""
import hashlib, json, os, sys, time
sys.path.insert(0, '/home/claude/dcf-genefinder/tools_dev')
sys.path.insert(0, '/home/claude/dcf-genefinder')
T = '/home/claude/dcf-genefinder/tools_dev/'
for f, h in (('dcf_bands_L4305.py', '514971e71e11f8dc676e5cc8c80a4807d56bd4e697b6464d7271eac7054b07de'),
             ('dcf_select_v2.py', '631906adb50eee31b9f19aa7bef6b50a77b9d78089f853fac4a92a700b385107')):
    assert hashlib.sha256(open(T + f, 'rb').read()).hexdigest() == h, f + ' changed - abort'

import dcf_bands_L4305 as M
import dcf_select_v2 as S

PLAN = (('gc_rich', (63.0, 76.0), 70),)


def _resolve(acc):
    time.sleep(0.5)
    try:
        return S.resolve_sequence_accession(acc)
    except Exception:
        return None     # harness then drops it as 'no assembled-molecule accession' (dropped, not swapped)

if __name__ == '__main__':
    wd = sys.argv[1]; os.makedirs(wd, exist_ok=True)
    rows, dropped, log = [], [], {}
    cands = S.scan_candidates(log)
    picked = {}
    for band, rng, n in PLAN:
        picked.update(S.select_checked(cands, {band: rng}, n, log, resolver=_resolve))
    json.dump({'selection_log': log, 'selected': picked}, open(os.path.join(wd, 'selection.json'), 'w'), indent=1)
    print('SELECTION', json.dumps(log), flush=True)
    for band, _, _ in PLAN:
        for c in picked[band]:
            acc = c['accession']
            sa = c.get('seq_accession')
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
