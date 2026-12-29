#!/usr/bin/env python3
"""DCF L4309 frozen map selector (L4305 rule, amended ordering). Gary NOMEREMORTAL Mason. MIT. Not for medical use.

Picks the two unseen ENCODE intact Hi-C loop maps by a rule fixed before any candidate is listed:
  1. SEEN = every ENCSR/ENCFF accession written anywhere in dcf-math or dcf-genefinder (text files),
     plus the biosample term name of every ENCODE dataset those accessions belong to,
     plus the explicit names in SEEN_NAMES below (the Manuscript 3 cell types).
  2. CANDIDATES = released GRCh38 human File objects with output_type "loops", file_format "bedpe",
     assay_title "intact Hi-C".
  3. Drop a candidate if its accession is SEEN or its biosample term name (lower-case) is in SEEN.
  4. Group the rest by biosample term name. In each group choose the LARGEST file_size, then the lowest
     accession. Order groups by that file's size, DESCENDING (L4305 was voided because its dataset-order rule
     picked two small preferred tissue maps of 5,938 and 9,391 loops; file size is the loop-count proxy).
  5. Take the first TWO groups. Fewer than two -> the round is void.
Writes selection.json. With --download DIR, fetches each chosen file into its own new sub-directory
and checks the md5 against ENCODE metadata (mismatch -> exit 1).
Usage: python3 -I dcf_select_L4309.py REPO_ROOT_1 REPO_ROOT_2 OUT_JSON [--download DIR]
"""
import json, os, re, sys, hashlib, time, urllib.request, urllib.parse

API = 'https://www.encodeproject.org'
SEEN_NAMES = ['h1', 'hffc6', 'k562', 'hepg2', 'imr-90', 'gm12878', 'sk-n-sh', 'wtc11', 'mcf-7', 'a549',
              'hct116', 'endothelial cell of umbilical vein', 'cd4-positive, alpha-beta t cell',
              'activated cd4-positive, alpha-beta t cell', 't-cell', 'astrocyte', 'motor neuron']

def get(path, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(API + path, headers={'Accept': 'application/json'})
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.load(r)
        except Exception as e:
            if k == tries - 1: raise
            time.sleep(2 * (k + 1))

def seen_accessions(roots):
    acc = set()
    for root in roots:
        for d, _, fs in os.walk(root):
            if '/.git' in d: continue
            for f in fs:
                if not f.endswith(('.md', '.txt', '.py', '.sh', '.csv', '.tsv', '.json')): continue
                try: s = open(os.path.join(d, f), encoding='utf-8', errors='ignore').read()
                except OSError: continue
                acc.update(re.findall(r'ENC(?:SR|FF)[0-9]{3}[A-Z]{3}', s))
    return acc

def term_of(acc):
    try:
        j = get('/%s/?format=json&frame=embedded' % acc)
    except Exception:
        return None
    if acc.startswith('ENCFF'):
        ds = j.get('dataset')
        if not ds: return None
        try: j = get(ds + '?format=json&frame=embedded')
        except Exception: return None
    bo = j.get('biosample_ontology') or {}
    t = bo.get('term_name') if isinstance(bo, dict) else None
    return t.lower() if t else None

def main():
    roots, out = sys.argv[1:3], sys.argv[3]
    dl = sys.argv[sys.argv.index('--download') + 1] if '--download' in sys.argv else None
    acc = seen_accessions(roots)
    assert len(acc) >= 50, 'seen-accession scan found too few accessions (%d)' % len(acc)
    terms = set(SEEN_NAMES)
    for a in sorted(acc):
        t = term_of(a)
        if t: terms.add(t)
    q = ('/search/?type=File&output_type=loops&file_format=bedpe&assay_title=intact+Hi-C&assembly=GRCh38'
         '&status=released&format=json&limit=all&frame=object')
    res = get(q).get('@graph', [])
    cands = []
    for f in res:
        a = f['accession']
        t = None
        bo = f.get('biosample_ontology')
        if isinstance(bo, str):
            try: t = get(bo + '?format=json').get('term_name', '').lower()
            except Exception: t = None
        if not t: t = term_of(a)
        if not t or a in acc or t in terms: continue
        cands.append(dict(accession=a, term=t, dataset=f.get('dataset', ''), size=f.get('file_size', 0) or 0,
                          preferred=bool(f.get('preferred_default')), md5=f.get('md5sum', ''),
                          href=f.get('href', '/files/%s/@@download/%s.bedpe.gz' % (a, a))))
    groups = {}
    for c in cands: groups.setdefault(c['term'], []).append(c)
    pick = []
    for t, L in groups.items():
        L.sort(key=lambda c: (-c['size'], c['accession']))
        pick.append(L[0])
    pick.sort(key=lambda c: (-c['size'], c['accession']))
    sel = dict(n_seen_accessions=len(acc), n_seen_terms=len(terms), n_candidates_raw=len(res),
               n_eligible=len(cands), chosen=pick[:2], void=len(pick) < 2)
    json.dump(sel, open(out, 'w'), indent=1)
    print(json.dumps({k: v for k, v in sel.items() if k != 'chosen'}), [ (c['accession'], c['term']) for c in pick[:2]])
    if dl and not sel['void']:
        for c in pick[:2]:
            d = os.path.join(dl, c['accession']); os.makedirs(d, exist_ok=False)
            p = os.path.join(d, c['accession'] + '.bedpe.gz')
            urllib.request.urlretrieve(API + c['href'], p)
            m = hashlib.md5(open(p, 'rb').read()).hexdigest()
            print('downloaded', p, 'md5', m, 'expected', c['md5'])
            if c['md5'] and m != c['md5']: sys.exit(1)
    return 0

if __name__ == '__main__':
    sys.exit(main())
