"""dcf_select.py - reusable genome chooser (lead E90: make E87 the standing rule).

No future round picks organisms by name. A round asks this module for N genomes in a measured band and
gets a deterministic, audit-logged list back from the NCBI Datasets API.

Rule (same as frozen in PREREGISTERED_L4305_bands.txt, now a library):
  1. page through every complete, reference-only assembly of a taxon (default 2 = Bacteria);
  2. keep accession, organism_name, assembly_stats.gc_percent, total_sequence_length;
  3. discard records missing a field or outside the length window;
  4. keep records whose REPORTED gc_percent falls in the band (selection only: scoring bands must still be
     decided from GC recomputed from the fetched sequence);
  5. drop genera in seen_names.txt and any excluded genera (default: table-4 Mollicutes) - dropped, not swapped;
  6. one candidate per genus, the one whose accession sorts first;
  7. sort by accession and take the first N.

Usage as a library:
    import dcf_select as S
    cands = S.scan_candidates(log)              # one scan, reuse for every band
    picked = S.select(cands, {'gc_rich': (63.0, 76.0)}, 20, log)
Usage from the shell (writes the full candidate table and the pick to JSON, fetches no sequence):
    python3 -I dcf_select.py OUT.json gc_rich=63:76 at_rich=28:43 --n 20

Gary NOMEREMORTAL Mason. Not for medical use.
"""
import json, sys, time, urllib.request, urllib.parse
from collections import Counter

D = 'https://api.ncbi.nlm.nih.gov/datasets/v2alpha/'
E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
SEEN = '/home/claude/dcf-genefinder/seen_names.txt'
LEN_MIN, LEN_MAX = 1_000_000, 12_000_000
TABLE4 = frozenset({'mycoplasma', 'mycoplasmopsis', 'metamycoplasma', 'mesomycoplasma', 'malacoplasma',
                    'ureaplasma', 'spiroplasma', 'mesoplasma', 'entomoplasma', 'acholeplasma',
                    'hepatoplasma', 'candidatus'})


def _get(u, timeout=120, tries=4):
    last = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(u, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last = e
            time.sleep(2.0 * (2 ** k))
    raise last


def seen_genera(path=SEEN):
    out = set()
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        out.add(line.strip().split(' ')[0].lower())
    return out


def scan_candidates(log, taxon=2, len_min=LEN_MIN, len_max=LEN_MAX):
    cands, token, pages = [], None, 0
    while True:
        u = (D + 'genome/taxon/%d/dataset_report?filters.assembly_level=complete_genome'
             '&filters.reference_only=true&returned_content=COMPLETE&page_size=100' % taxon)
        if token:
            u += '&page_token=' + urllib.parse.quote(token)
        d = json.loads(_get(u, timeout=180).decode())
        pages += 1
        for r in d.get('reports', []):
            acc = r.get('accession')
            org = (r.get('organism') or {}).get('organism_name')
            st = r.get('assembly_stats') or {}
            gc = st.get('gc_percent')
            try:
                ln = int(st.get('total_sequence_length') or 0)
            except Exception:
                ln = 0
            if not acc or not org or gc is None:
                continue
            if ln < len_min or ln > len_max:
                continue
            cands.append({'accession': acc, 'organism_name': org, 'gc_percent': float(gc), 'length': ln})
        token = d.get('next_page_token')
        time.sleep(0.4)
        if not token:
            break
    log['pages_scanned'] = pages
    log['candidates_after_length_filter'] = len(cands)
    return cands


def select(cands, bands, n, log, exclude=TABLE4, seen_path=SEEN):
    """bands: {name: (lo, hi)} on REPORTED gc_percent. Returns {name: [candidate dicts]}."""
    seen = seen_genera(seen_path)
    picked = {}
    for band, (lo, hi) in bands.items():
        by_genus, drops = {}, Counter()
        for c in cands:
            if not (lo <= c['gc_percent'] <= hi):
                continue
            g = c['organism_name'].split()[0].lower()
            if g in exclude:
                drops['excluded'] += 1
                continue
            if g in seen:
                drops['genus_seen'] += 1
                continue
            prev = by_genus.get(g)
            if prev is None or c['accession'] < prev['accession']:
                by_genus[g] = c
        pool = sorted(by_genus.values(), key=lambda c: c['accession'])
        log[band] = {'in_band': sum(1 for c in cands if lo <= c['gc_percent'] <= hi),
                     'dropped_excluded': drops['excluded'], 'dropped_genus_seen': drops['genus_seen'],
                     'distinct_unseen_genera': len(pool), 'taken': min(n, len(pool))}
        picked[band] = pool[:n]
    return picked


def resolve_sequence_accession(acc):
    """Largest assembled-molecule RefSeq (else GenBank) accession for an assembly."""
    u = D + 'genome/accession/%s/sequence_reports?page_size=100' % urllib.parse.quote(acc)
    d = json.loads(_get(u, timeout=180).decode())
    best = None
    for r in d.get('reports', []):
        if r.get('role') and r['role'] != 'assembled-molecule':
            continue
        ra = r.get('refseq_accession') or r.get('genbank_accession')
        try:
            ln = int(r.get('length') or 0)
        except Exception:
            ln = 0
        if not ra:
            continue
        if best is None or ln > best[1]:
            best = (ra, ln)
    return best[0] if best else None


def efetch_acc(seq_acc, path):
    u = E + 'efetch.fcgi?db=nuccore&id=%s&rettype=gbwithparts&retmode=text' % urllib.parse.quote(seq_acc)
    open(path, 'wb').write(_get(u, timeout=600))


if __name__ == '__main__':
    out = sys.argv[1]
    n = 20
    bands = {}
    args = sys.argv[2:]
    i = 0
    while i < len(args):
        if args[i] == '--n':
            n = int(args[i + 1]); i += 2; continue
        name, rng = args[i].split('=')
        lo, hi = rng.split(':')
        bands[name] = (float(lo), float(hi)); i += 1
    log = {}
    cands = scan_candidates(log)
    picked = select(cands, bands, n, log)
    json.dump({'selection_log': log, 'selected': picked}, open(out, 'w'), indent=1)
    print(json.dumps(log))
