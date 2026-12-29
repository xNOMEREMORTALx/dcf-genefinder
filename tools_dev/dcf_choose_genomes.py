#!/usr/bin/env python3
"""dcf_choose_genomes.py - choose unseen genomes by MEASURED property, never by name (lead E87/E90).

Two rounds were lost to picking organisms from memory. L4297 lost both bands to transient network failures;
L4301 fixed that and still filled the GC-rich band only 6 of 20, because the rare type strains chosen by name
have no RefSeq complete genome. L4305 replaced the name list with this rule and filled it 20 of 20 - there
were 509 unseen GC-rich genera available all along.

THE RULE. Page every complete, reference-only assembly for a taxon from the NCBI Datasets API; keep the
measured fields; filter on a numeric band; drop seen genera and table-4 genera; keep one genome per genus;
sort by accession and take the first N. Deterministic, reproducible from the arguments alone, and it never
needs an organism name.

A round must still decide band membership for SCORING by recomputing the property from the fetched sequence.
The API value is for selection only.

    python3 -I dcf_choose_genomes.py --gc 63 76 --n 20 --out picks.json
    python3 -I dcf_choose_genomes.py --gc 28 43 --n 20 --taxon 2 --seen ../seen_names.txt

Gary NOMEREMORTAL Mason. Not for medical use.
"""
import argparse, json, sys, time, urllib.parse, urllib.request

D = 'https://api.ncbi.nlm.nih.gov/datasets/v2alpha/'
E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
# table-4 (Mollicutes) genera: --draft is table 11 only
TABLE4 = {'mycoplasma', 'mycoplasmopsis', 'metamycoplasma', 'mesomycoplasma', 'malacoplasma',
          'ureaplasma', 'spiroplasma', 'mesoplasma', 'entomoplasma', 'acholeplasma',
          'hepatoplasma', 'candidatus'}


def get(u, timeout=180, tries=4):
    last = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(u, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last = e
            time.sleep(2.0 * (2 ** k))          # 2, 4, 8, 16 s
    raise last


def seen_genera(path):
    out = set()
    if not path:
        return out
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        out.add(line.strip().split(' ')[0].lower())
    return out


def scan(taxon, len_min, len_max, log):
    """Every complete reference assembly for the taxon, with its measured fields."""
    cands, token, pages = [], None, 0
    while True:
        u = (D + 'genome/taxon/%s/dataset_report?filters.assembly_level=complete_genome'
             '&filters.reference_only=true&returned_content=COMPLETE&page_size=100' % taxon)
        if token:
            u += '&page_token=' + urllib.parse.quote(token)
        d = json.loads(get(u).decode())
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
            cands.append({'accession': acc, 'organism_name': org,
                          'gc_percent': float(gc), 'length': ln})
        token = d.get('next_page_token')
        time.sleep(0.4)
        if not token:
            break
    log['pages_scanned'] = pages
    log['candidates_after_length_filter'] = len(cands)
    return cands


def choose(cands, lo, hi, n, seen, log, allow_table4=False):
    by_genus, n_table4, n_seen, in_band = {}, 0, 0, 0
    for c in cands:
        if not (lo <= c['gc_percent'] <= hi):
            continue
        in_band += 1
        g = c['organism_name'].split()[0].lower()
        if not allow_table4 and g in TABLE4:
            n_table4 += 1
            continue
        if g in seen:
            n_seen += 1
            continue
        prev = by_genus.get(g)
        if prev is None or c['accession'] < prev['accession']:
            by_genus[g] = c
    pool = sorted(by_genus.values(), key=lambda c: c['accession'])
    log.update({'band': [lo, hi], 'in_band': in_band, 'dropped_table4': n_table4,
                'dropped_genus_seen': n_seen, 'distinct_unseen_genera': len(pool),
                'taken': min(n, len(pool))})
    return pool[:n]


def sequence_accession(acc):
    """Largest assembled-molecule accession for an assembly, for efetch."""
    u = D + 'genome/accession/%s/sequence_reports?page_size=100' % urllib.parse.quote(acc)
    d = json.loads(get(u).decode())
    best = None
    for r in d.get('reports', []):
        if r.get('role') and r['role'] != 'assembled-molecule':
            continue
        ra = r.get('refseq_accession') or r.get('genbank_accession')
        try:
            ln = int(r.get('length') or 0)
        except Exception:
            ln = 0
        if ra and (best is None or ln > best[1]):
            best = (ra, ln)
    return best[0] if best else None


def efetch(seq_acc, path):
    u = E + 'efetch.fcgi?db=nuccore&id=%s&rettype=gbwithparts&retmode=text' % urllib.parse.quote(seq_acc)
    open(path, 'wb').write(get(u, timeout=600))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--gc', nargs=2, type=float, required=True, metavar=('LO', 'HI'),
                    help='GC percent band for SELECTION only (e.g. 63 76)')
    ap.add_argument('--n', type=int, default=20, help='how many to take (default 20)')
    ap.add_argument('--taxon', default='2', help='NCBI taxon id (default 2, Bacteria)')
    ap.add_argument('--seen', default='seen_names.txt', help='seen-genera list to exclude')
    ap.add_argument('--len', nargs=2, type=int, default=[1_000_000, 12_000_000],
                    metavar=('MIN', 'MAX'))
    ap.add_argument('--allow-table4', action='store_true')
    ap.add_argument('--resolve', action='store_true',
                    help='also resolve each pick to a sequence accession (slower)')
    ap.add_argument('--out', help='write JSON here instead of stdout')
    a = ap.parse_args()

    log = {}
    cands = scan(a.taxon, a.len[0], a.len[1], log)
    picks = choose(cands, a.gc[0], a.gc[1], a.n, seen_genera(a.seen), log, a.allow_table4)
    if a.resolve:
        for c in picks:
            try:
                c['seq_accession'] = sequence_accession(c['accession'])
            except Exception as e:
                c['seq_accession'] = None
                c['resolve_error'] = str(e)
            time.sleep(0.5)

    out = {'selection_log': log, 'selected': picks}
    txt = json.dumps(out, indent=1)
    if a.out:
        open(a.out, 'w').write(txt)
        print('%d picked of %d unseen genera in band %s; log: %s'
              % (len(picks), log['distinct_unseen_genera'], a.gc, json.dumps(log)), file=sys.stderr)
    else:
        print(txt)
    if len(picks) < a.n:
        print('WARNING: only %d available, fewer than the %d requested' % (len(picks), a.n),
              file=sys.stderr)


if __name__ == '__main__':
    main()
