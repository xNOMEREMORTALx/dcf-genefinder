"""dcf_bands_L4305.py - DCF L4305 harness (leads E87, E82, E79, E77).

Third attempt at E82. The ONLY change from dcf_bands_L4301.py is the fetcher: genomes are now selected on a
MEASURED PROPERTY (reported GC and assembly level, from the NCBI Datasets API) instead of from a hand-written
list of organism names. That is lead E87. No organism name appears anywhere in this file.

ident(), delta_of(), analyse(), genus_seen() and the drop-not-swap rule are copied BYTE-FOR-BYTE from
dcf_bands_L4301.py. Band membership for scoring is still decided by GC RECOMPUTED FROM THE SEQUENCE.

Gary NOMEREMORTAL Mason. Genomes selected by measured property, then identified and accepted BY CONTENT only.
"""
import re, os, sys, json, time, subprocess, urllib.request, urllib.parse
sys.path.insert(0, '/home/claude/dcf-genefinder')
import numpy as np
import dcf_genefinder_mobile as _G
from collections import Counter
GF = '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'
E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
D = 'https://api.ncbi.nlm.nih.gov/datasets/v2alpha/'
SEEN = '/home/claude/dcf-genefinder/seen_names.txt'

# ---- E87 selection rule, frozen in PREREGISTERED_L4305_bands.txt --------------------------------
BAND_GC_RICH = (63.0, 76.0)      # selection only, from the API's reported gc_percent
BAND_AT_RICH = (28.0, 43.0)
LEN_MIN, LEN_MAX = 1_000_000, 12_000_000
PER_BAND = 20
# table-4 (Mollicutes) genera, excluded by design because --draft is table 11 only
TABLE4 = {'mycoplasma', 'mycoplasmopsis', 'metamycoplasma', 'mesomycoplasma', 'malacoplasma',
          'ureaplasma', 'spiroplasma', 'mesoplasma', 'entomoplasma', 'acholeplasma',
          'hepatoplasma', 'candidatus'}


def _get(u, timeout=120, tries=4):
    last = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(u, timeout=timeout) as r: return r.read()
        except Exception as e:
            last = e; time.sleep(2.0 * (2 ** k))      # 2, 4, 8, 16 s
    raise last


def seen_genera():
    out = set()
    for line in open(SEEN):
        if line.startswith('#') or not line.strip(): continue
        out.add(line.strip().split(' ')[0].lower())
    return out


def scan_candidates(log):
    """Page through every complete, reference-only bacterial assembly and keep the measured fields."""
    cands, token, pages = [], None, 0
    while True:
        u = (D + 'genome/taxon/2/dataset_report?filters.assembly_level=complete_genome'
             '&filters.reference_only=true&returned_content=COMPLETE&page_size=100')
        if token: u += '&page_token=' + urllib.parse.quote(token)
        d = json.loads(_get(u, timeout=180).decode())
        pages += 1
        for r in d.get('reports', []):
            acc = r.get('accession')
            org = (r.get('organism') or {}).get('organism_name')
            st = r.get('assembly_stats') or {}
            gc = st.get('gc_percent')
            try: ln = int(st.get('total_sequence_length') or 0)
            except Exception: ln = 0
            if not acc or not org or gc is None: continue
            if ln < LEN_MIN or ln > LEN_MAX: continue
            cands.append({'accession': acc, 'organism_name': org,
                          'gc_percent': float(gc), 'length': ln})
        token = d.get('next_page_token')
        time.sleep(0.4)
        if not token: break
    log['pages_scanned'] = pages
    log['candidates_after_length_filter'] = len(cands)
    return cands


def select(cands, log):
    seen = seen_genera()
    picked = {}
    for band, (lo, hi) in (('gc_rich', BAND_GC_RICH), ('at_rich', BAND_AT_RICH)):
        pool, by_genus = [], {}
        drops = Counter()
        for c in cands:
            if not (lo <= c['gc_percent'] <= hi): continue
            g = c['organism_name'].split()[0].lower()
            if g in TABLE4: drops['table4'] += 1; continue
            if g in seen: drops['genus_seen'] += 1; continue
            prev = by_genus.get(g)
            if prev is None or c['accession'] < prev['accession']:
                by_genus[g] = c
        pool = sorted(by_genus.values(), key=lambda c: c['accession'])
        log[band] = {'in_band': sum(1 for c in cands if lo <= c['gc_percent'] <= hi),
                     'dropped_table4': drops['table4'], 'dropped_genus_seen': drops['genus_seen'],
                     'distinct_unseen_genera': len(pool), 'taken': min(PER_BAND, len(pool))}
        picked[band] = pool[:PER_BAND]
    return picked


def resolve_sequence_accession(acc):
    """Largest assembled-molecule RefSeq accession for an assembly."""
    u = D + 'genome/accession/%s/sequence_reports?page_size=100' % urllib.parse.quote(acc)
    d = json.loads(_get(u, timeout=180).decode())
    best = None
    for r in d.get('reports', []):
        if r.get('role') and r['role'] != 'assembled-molecule': continue
        ra = r.get('refseq_accession') or r.get('genbank_accession')
        try: ln = int(r.get('length') or 0)
        except Exception: ln = 0
        if not ra: continue
        if best is None or ln > best[1]: best = (ra, ln)
    return best[0] if best else None


def efetch_acc(seq_acc, path):
    u = E + 'efetch.fcgi?db=nuccore&id=%s&rettype=gbwithparts&retmode=text' % urllib.parse.quote(seq_acc)
    open(path, 'wb').write(_get(u, timeout=600))


# ---- everything below is copied byte-for-byte from dcf_bands_L4301.py ---------------------------
def ident(path):
    txt = open(path, encoding='utf-8', errors='replace').read()
    mL = re.search(r'^LOCUS.*$', txt, re.M); mD = re.search(r'^DEFINITION.*$', txt, re.M)
    if not (mL and mD): return None
    seq = ''.join(re.findall(r'[acgtn]', txt.split('ORIGIN')[-1])).upper()
    if len(seq) < 400000: return None
    ncds = txt.count('\n     CDS ')
    if ncds < 300: return None
    return {'locus': mL.group(0).strip()[:95], 'definition': mD.group(0).strip()[:95],
            'bp': len(seq), 'gc': (seq.count('G') + seq.count('C')) / len(seq),
            'cds': ncds, 'seq': seq}


def genus_seen(defn):
    g = re.sub(r'^DEFINITION\s+', '', defn).split()[0]
    for line in open(SEEN):
        if line.startswith('#'): continue
        if line.strip().split(' ')[0].lower() == g.lower(): return True, g
    return False, g


def delta_of(seq):
    F = seq; R = _G.revcomp(F); AF, AR = _G.arr(F), _G.arr(R)
    kept, LC, LN, _u = _G.selftrain(F, R, AF, AR, _G.STOPS['11'], 300, 600)
    gaps = []
    for Aq in (AF, AR):
        n = len(Aq); prev = np.roll(Aq, 1); t = np.zeros((3, n))
        for f in range(3):
            t[f] = LC[(np.arange(n) - f) % 3, prev, Aq] - LN[prev, Aq]
        t[:, 0] = 0
        sv = np.sort(t, axis=0); gaps.append(sv[2] - sv[1])
    g = np.concatenate(gaps)
    assert g.size > 0, 'no frame-score gaps computed'
    return (float(np.median(g)), float(np.mean(g)), float(np.percentile(g, 75)))


def analyse(info, wd, tag):
    seq = info['seq']; N = len(seq)
    fa = os.path.join(wd, tag + '.fasta')
    open(fa, 'w').write('>%s\n' % tag + '\n'.join(seq[i:i+70] for i in range(0, N, 70)) + '\n')
    od = os.path.join(wd, tag + '_out'); os.makedirs(od, exist_ok=True)
    out = subprocess.run([sys.executable, '-I', GF, fa, '--draft'],
                         capture_output=True, text=True, timeout=10800, cwd=od).stdout
    mS = re.search(r'codon-phase strength S = ([\d.]+)', out)
    rows = [l.split() for l in open(os.path.join(od, 'pred_draft_frameshifts.txt'))
            if not l.startswith('#') and l.split()]
    sw = [r for r in rows if r[0].isdigit()]
    at = gc = 0
    for m in re.finditer(r'([ACGT])\1{2,}', seq):
        if m.group(1) in 'AT': at += 1
        else: gc += 1
    assert at + gc > 0, 'no homopolymer runs found in %s' % tag
    sat = sum(1 for r in sw if len(r) > 3 and r[3] and r[3][0] in 'AT')
    sgc = sum(1 for r in sw if len(r) > 3 and r[3] and r[3][0] in 'GC')
    dmed, dmean, dp75 = delta_of(seq)
    return {'tag': tag, 'locus': info['locus'], 'definition': info['definition'],
            'delta_median': round(dmed, 5), 'delta_mean': round(dmean, 5), 'delta_p75': round(dp75, 5),
            'recoup_hp_bases': round(6.0 / dmed, 2) if dmed > 0 else None,
            'bp': N, 'gc': round(info['gc'], 4), 'cds': info['cds'],
            'phase_S': float(mS.group(1)) if mS else None,
            'switches': len(sw), 'sw_per_Mb': round(len(sw) / N * 1e6, 1),
            'runs': at + gc, 'runs_per_Mb': round((at + gc) / N * 1e6, 1),
            'sw_per_1000_runs': round(1000 * len(sw) / (at + gc), 3),
            'at_runs': at, 'gc_runs': gc,
            'at_rate': round(1000 * sat / at, 3) if at else None,
            'gc_rate': round(1000 * sgc / gc, 3) if gc else None}


if __name__ == '__main__':
    wd = sys.argv[1]; os.makedirs(wd, exist_ok=True); rows = []; dropped = []
    log = {}
    cands = scan_candidates(log)
    picked = select(cands, log)
    json.dump({'selection_log': log,
               'selected': {b: [{k: c[k] for k in ('accession', 'organism_name', 'gc_percent', 'length')}
                                for c in picked[b]] for b in picked}},
              open(os.path.join(wd, 'selection.json'), 'w'), indent=1)
    print('SELECTION', json.dumps(log), flush=True)
    for band in ('gc_rich', 'at_rich'):
        for c in picked[band]:
            acc = c['accession']
            try:
                sa = resolve_sequence_accession(acc); time.sleep(0.5)
            except Exception as e:
                dropped.append([acc, 'sequence_reports failed: %s' % e]); continue
            if not sa:
                dropped.append([acc, 'no assembled-molecule accession']); continue
            p = os.path.join(wd, '%s.gb' % sa.replace('.', '_'))
            try:
                efetch_acc(sa, p); time.sleep(1.5)
            except Exception as e:
                dropped.append([acc, 'efetch %s failed: %s' % (sa, e)]); continue
            info = ident(p)
            if info is None:
                dropped.append([acc, '%s failed content checks' % sa]); continue
            seen, g = genus_seen(info['definition'])
            if seen:
                dropped.append([acc, 'genus %s is SEEN - dropped, not swapped' % g]); continue
            r = analyse(info, wd, sa.replace('.', '_'))
            r['assembly'] = acc; r['seq_accession'] = sa
            r['api_gc_percent'] = c['gc_percent']; r['sel_band'] = band
            rows.append(r)
            print(json.dumps(r), flush=True)
            try: os.remove(p)
            except Exception: pass
    json.dump({'rows': rows, 'dropped': dropped, 'selection_log': log},
              open(sys.argv[2], 'w'), indent=1)
    print('dropped:', json.dumps(dropped))
