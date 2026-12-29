#!/usr/bin/env python3
"""DCF L4329 frozen map selector: L4317 eligibility, split into MUSCLE and NON-MUSCLE, two of each. Gary NOMEREMORTAL Mason. MIT. Not for medical use.

Rule, fixed before any L4313 candidate is listed:
  1. SEEN accessions = every ENCSR/ENCFF accession written in dcf-math or dcf-genefinder (text files).
     SEEN ontologies = the biosample ontology of every dataset those accessions belong to.
     From them: SEEN_TERMS (term names), SEEN_ORGANS (organ_slims), and SEEN_CELLS (cell_slims).
  2. CANDIDATES = released GRCh38 human File objects, output_type loops, file_format bedpe, assay_title intact Hi-C.
  3. A candidate is EXCLUDED if any of:
       its accession is SEEN; its term name is in SEEN_TERMS;
       its ontology system_slims contains "immune system";
       its cell_slims meets {T cell, B cell, leukocyte, hematopoietic cell, lymphocyte of B lineage, endothelial cell,
                             natural killer cell, monocyte, myeloid cell};
       its classification is "cell line" (the ten-cell-type ChIA-PET panel was mostly lines; this round tests tissues
         and primary cells);
       its file_size < 1,100,000 bytes (loop-count proxy: 20,000 loops ~ 1.1 MB; L4305 lesson).
  4. MUSCLE iff organ_slims meets {heart, musculature of body, arterial blood vessel} or any cell_slim contains
     'muscle' or the term name contains 'muscle' or 'myocard'. Everything else eligible is NON-MUSCLE.
  5. Within each class: largest file per term, then largest per FIRST organ slim; order by size descending, ties by
     accession; take the first TWO of each class. Fewer than two in either class -> void.
Usage: python3 -I dcf_select_L4329.py REPO1 REPO2 OUT_JSON [--download DIR]
"""
import json, os, re, sys, hashlib, time, urllib.request

API = 'https://www.encodeproject.org'
BAD_CELLS = {'t cell', 'b cell', 'leukocyte', 'hematopoietic cell', 'lymphocyte of b lineage', 'endothelial cell',
             'natural killer cell', 'monocyte', 'myeloid cell'}
_cache = {}

def get(path, tries=4):
    if path in _cache: return _cache[path]
    for k in range(tries):
        try:
            req = urllib.request.Request(API + path, headers={'Accept': 'application/json'})
            with urllib.request.urlopen(req, timeout=60) as r:
                _cache[path] = json.load(r); return _cache[path]
        except Exception:
            if k == tries - 1: raise
            time.sleep(2 * (k + 1))

def seen_accessions(roots):
    acc = set()
    for root in roots:
        for d, _, fs in os.walk(root):
            if '/.git' in d: continue
            for f in fs:
                if f.endswith(('.md', '.txt', '.py', '.sh', '.csv', '.tsv', '.json')):
                    try: acc.update(re.findall(r'ENC(?:SR|FF)[0-9]{3}[A-Z]{3}', open(os.path.join(d, f), encoding='utf-8', errors='ignore').read()))
                    except OSError: pass
    return acc

def onto(bo):
    if isinstance(bo, dict): return bo
    if isinstance(bo, str):
        try: return get(bo + '?format=json')
        except Exception: return {}
    return {}

def onto_of_acc(acc):
    try:
        j = get('/%s/?format=json&frame=object' % acc)
        if acc.startswith('ENCFF'):
            j = get(j['dataset'] + '?format=json&frame=object')
        return onto(j.get('biosample_ontology'))
    except Exception:
        return {}

def low(xs): return {str(x).lower() for x in (xs or [])}

def main():
    roots, out = sys.argv[1:3], sys.argv[3]
    dl = sys.argv[sys.argv.index('--download') + 1] if '--download' in sys.argv else None
    acc = seen_accessions(roots)
    assert len(acc) >= 50, 'too few seen accessions (%d)' % len(acc)
    terms, organs = set(), set()
    for a in sorted(acc):
        o = onto_of_acc(a)
        if o.get('term_name'): terms.add(o['term_name'].lower())
        organs |= low(o.get('organ_slims'))
    res = get('/search/?type=File&output_type=loops&file_format=bedpe&assay_title=intact+Hi-C&assembly=GRCh38'
              '&status=released&format=json&limit=all&frame=object').get('@graph', [])
    cands, reasons = [], {}
    for f in res:
        o = onto(f.get('biosample_ontology'))
        t = (o.get('term_name') or '').lower(); org = low(o.get('organ_slims')); cells = low(o.get('cell_slims'))
        why = None
        if f['accession'] in acc: why = 'seen accession'
        elif not t or t in terms: why = 'seen term'
        elif 'immune system' in low(o.get('system_slims')): why = 'immune'
        elif cells & BAD_CELLS: why = 'excluded lineage'
        elif (o.get('classification') or '').lower() == 'cell line': why = 'cell line'
        elif (f.get('file_size') or 0) < 1100000: why = 'too small'
        reasons[why or 'eligible'] = reasons.get(why or 'eligible', 0) + 1
        if why: continue
        musc = bool(org & {'heart', 'musculature of body', 'arterial blood vessel'}) or any('muscle' in c for c in cells) or 'muscle' in t or 'myocard' in t
        cands.append(dict(accession=f['accession'], term=t, organ=(sorted(org) or ['(none)'])[0], muscle=musc,
                          classification=o.get('classification'), dataset=f.get('dataset', ''),
                          size=f.get('file_size', 0), md5=f.get('md5sum', ''), href=f.get('href')))
    pick = []
    for cls in (True, False):
        best = {}
        for c in sorted([c for c in cands if c['muscle'] == cls], key=lambda c: (-c['size'], c['accession'])):
            best.setdefault(c['term'], c)
        byorg = {}
        for c in sorted(best.values(), key=lambda c: (-c['size'], c['accession'])):
            byorg.setdefault(c['organ'], c)
        pick += sorted(byorg.values(), key=lambda c: (-c['size'], c['accession']))[:2]
    sel = dict(n_seen_accessions=len(acc), n_seen_terms=len(terms), seen_organs=sorted(organs),
               n_candidates_raw=len(res), exclusion_counts=reasons, chosen=pick, void=(sum(c['muscle'] for c in pick) < 2 or sum(not c['muscle'] for c in pick) < 2))
    json.dump(sel, open(out, 'w'), indent=1)
    print(json.dumps({k: v for k, v in sel.items() if k != 'chosen'}), [(c['accession'], c['term'], c['organ'], 'MUSCLE' if c['muscle'] else 'non-muscle') for c in pick])
    if dl and not sel['void']:
        for c in pick:
            d = os.path.join(dl, c['accession']); os.makedirs(d, exist_ok=False)
            p = os.path.join(d, c['accession'] + '.bedpe.gz')
            urllib.request.urlretrieve(API + c['href'], p)
            m = hashlib.md5(open(p, 'rb').read()).hexdigest()
            print('downloaded', p, 'md5', m, 'expected', c['md5'])
            if c['md5'] and m != c['md5']: return 1
    return 0

if __name__ == '__main__':
    sys.exit(main())
