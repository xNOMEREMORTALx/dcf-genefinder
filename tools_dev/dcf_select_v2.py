"""dcf_select_v2.py - reusable genome chooser, v2 (lead E100; v1 = dcf_select.py, hash 15343b82..., kept frozen).

v2 changes, prompted by L4333 (3 previously seen MID genomes slipped through):
  a. seen_genera() also reads genus aliases written as "Genus (Alias) species" and "[Genus] species";
  b. seen_species() adds a species-level check (genus aliases x species epithet), per the data rules;
  c. select_checked() walks the accession-sorted pool, resolves each candidate's sequence accession and SKIPS
     any whose accession (version stripped) is in seen_accessions.txt, until N are taken. This rule is declared
     here, in advance; skipped candidates are logged. It is the only place v2 replaces a candidate.
Everything else is identical to v1.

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
SEEN_ACC = '/home/claude/dcf-genefinder/seen_accessions.txt'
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


def _name_forms(line):
    """'Heliobacterium (Heliomicrobium) modesticaldum' -> ({'heliobacterium','heliomicrobium'}, 'modesticaldum')."""
    import re
    s = line.strip()
    alias = [a.lower() for a in re.findall(r'\(([A-Za-z]+)\)', s)]
    s = re.sub(r'\([^)]*\)', ' ', s).replace('[', ' ').replace(']', ' ')
    toks = s.split()
    if not toks:
        return set(), None
    gen = {toks[0].lower(), *alias}
    sp = toks[1].lower() if len(toks) > 1 else None
    return gen, sp


def seen_genera(path=SEEN):
    out = set()
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        out |= _name_forms(line)[0]
    return out


def seen_species(path=SEEN):
    out = set()
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        gen, sp = _name_forms(line)
        if sp:
            out |= {(g, sp) for g in gen}
    return out


def seen_accessions(path=SEEN_ACC):
    out = set()
    for line in open(path):
        t = line.strip()
        if t and not t.startswith('#'):
            out.add(t.split('.')[0].upper())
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
    seen_sp = seen_species(seen_path)
    picked = {}
    for band, (lo, hi) in bands.items():
        by_genus, drops = {}, Counter()
        for c in cands:
            if not (lo <= c['gc_percent'] <= hi):
                continue
            gen, sp = _name_forms(c['organism_name'])
            g = c['organism_name'].replace('[', '').replace(']', '').split()[0].lower()
            if gen & exclude:
                drops['excluded'] += 1
                continue
            if gen & seen or any((x, sp) in seen_sp for x in gen):
                drops['genus_seen'] += 1
                continue
            prev = by_genus.get(g)
            if prev is None or c['accession'] < prev['accession']:
                by_genus[g] = c
        pool = sorted(by_genus.values(), key=lambda c: c['accession'])
        log[band] = {'in_band': sum(1 for c in cands if lo <= c['gc_percent'] <= hi),
                     'dropped_excluded': drops['excluded'], 'dropped_genus_seen': drops['genus_seen'],
                     'distinct_unseen_genera': len(pool), 'taken': len(pool) if n is None else min(n, len(pool))}
        picked[band] = pool[:n] if n is not None else pool
    return picked


def select_checked(cands, bands, n, log, exclude=TABLE4, seen_path=SEEN, acc_path=SEEN_ACC, resolver=None):
    """v2 rule c: like select(), but resolve each candidate in accession order and skip seen sequence accessions."""
    resolver = resolver or resolve_sequence_accession
    seen_acc = seen_accessions(acc_path)
    pools = select(cands, bands, None, log, exclude, seen_path)
    picked = {}
    for band, pool in pools.items():
        take, skipped = [], []
        for c in pool:
            if len(take) >= n:
                break
            sa = resolver(c['accession'])
            if sa and sa.split('.')[0].upper() in seen_acc:
                skipped.append({'accession': c['accession'], 'seq_accession': sa, 'organism_name': c['organism_name']})
                continue
            c = dict(c, seq_accession=sa)
            take.append(c)
        log[band]['taken'] = len(take)
        log[band]['skipped_seen_accession'] = skipped
        picked[band] = take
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
