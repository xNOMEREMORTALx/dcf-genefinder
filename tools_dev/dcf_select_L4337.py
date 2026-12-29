#!/usr/bin/env python3
"""DCF L4337 frozen map selector: L4317 eligibility, maps whose organ has a lineage-matched ENCODE CTCF ChIA-PET (frozen table). Gary NOMEREMORTAL Mason. MIT. Not for medical use.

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
  4. Keep candidates with an organ slim in MATCH (frozen table below). Largest file per term; order by size
     descending; take up to FOUR, at most one per matched reference. Zero -> void.
  5. For each chosen map, the reference = that lineage's CTCF ChIA-PET experiment (lowest released accession for the
     term in MATCH): its largest released GRCh38 'loops' bedpe and largest 'peaks' bed.
Usage: python3 -I dcf_select_L4337.py REPO1 REPO2 OUT_JSON [--download DIR]
"""
import json, os, re, sys, hashlib, time, urllib.request, urllib.parse

API = 'https://www.encodeproject.org'
MATCH = [('lung', 'A549'), ('prostate gland', 'RWPE1'), ('mammary gland', 'mammary epithelial cell'),
         ('breast', 'mammary epithelial cell'), ('pancreas', 'Panc1'), ('large intestine', 'Caco-2'),
         ('colon', 'Caco-2'), ('kidney', 'HEK293'), ('liver', 'HepG2'), ('skin of body', 'BJ')]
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
        cands.append(dict(accession=f['accession'], term=t, organ=(sorted(org) or ['(none)'])[0], organs=sorted(org),
                          classification=o.get('classification'), dataset=f.get('dataset', ''),
                          size=f.get('file_size', 0), md5=f.get('md5sum', ''), href=f.get('href')))
    best = {}
    for c in sorted(cands, key=lambda c: (-c['size'], c['accession'])):
        best.setdefault(c['term'], c)
    pick, used = [], set()
    for c in sorted(best.values(), key=lambda c: (-c['size'], c['accession'])):
        ref = next((r for o, r in MATCH if o in c['organs']), None)
        if ref is None or ref in used or len(pick) >= 4: continue
        exps = get('/search/?type=Experiment&assay_title=ChIA-PET&target.label=CTCF&status=released'
                   '&biosample_ontology.term_name=%s&format=json&frame=embedded&limit=all' % urllib.parse.quote(ref)).get('@graph', [])
        if not exps: continue
        e = sorted(exps, key=lambda e: e['accession'])[0]
        fs = [f for f in e.get('files', []) if f.get('status') == 'released' and f.get('assembly') == 'GRCh38']
        lo = sorted([f for f in fs if f.get('output_type') == 'loops' and f.get('file_format') == 'bedpe'], key=lambda f: (-(f.get('file_size') or 0), f['accession']))
        pk = sorted([f for f in fs if f.get('output_type') == 'peaks' and f.get('file_format') == 'bed'], key=lambda f: (-(f.get('file_size') or 0), f['accession']))
        if not lo or not pk: continue
        c['ref_term'] = ref; c['ref_exp'] = e['accession']
        c['ref_loops'] = dict(accession=lo[0]['accession'], md5=lo[0].get('md5sum'), href=lo[0].get('href'))
        c['ref_peaks'] = dict(accession=pk[0]['accession'], md5=pk[0].get('md5sum'), href=pk[0].get('href'))
        used.add(ref); pick.append(c)
    sel = dict(n_seen_accessions=len(acc), n_seen_terms=len(terms), seen_organs=sorted(organs),
               n_candidates_raw=len(res), exclusion_counts=reasons, chosen=pick, void=len(pick) < 1)
    json.dump(sel, open(out, 'w'), indent=1)
    print(json.dumps({k: v for k, v in sel.items() if k != 'chosen'}), [(c['accession'], c['term'], c['organ'], c['ref_term']) for c in pick])
    if dl and not sel['void']:
        for c in pick:
            for acc, href, md5, ext in ((c['accession'], c['href'], c['md5'], '.bedpe.gz'),
                                        (c['ref_loops']['accession'], c['ref_loops']['href'], c['ref_loops']['md5'], '.bedpe.gz'),
                                        (c['ref_peaks']['accession'], c['ref_peaks']['href'], c['ref_peaks']['md5'], '.bed.gz')):
                d = os.path.join(dl, acc)
                if os.path.exists(d): continue
                os.makedirs(d)
                p = os.path.join(d, acc + ext)
                urllib.request.urlretrieve(API + href, p)
                m = hashlib.md5(open(p, 'rb').read()).hexdigest()
                print('downloaded', p, 'md5', m, 'expected', md5)
                if md5 and m != md5: return 1
    return 0

if __name__ == '__main__':
    sys.exit(main())
