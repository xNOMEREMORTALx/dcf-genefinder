"""dcf_select_v3.py - genome selector v3 (lead E109: lineage-balanced draw). Gary NOMEREMORTAL Mason. MIT.

Same filters as dcf_select_v2.py (imported unchanged, hash-checked): complete reference assemblies from the NCBI
Datasets API, reported-GC band, length filter, genus aliases, species check, seen names, table-4 Mollicutes excluded,
one genome per genus (lowest accession within the genus), seen sequence accessions skipped.
Change (E109): the per-band pool of unseen genera is put in a SEEDED RANDOM ORDER (numpy default_rng(seed)) instead
of accession order, so consecutive accessions from one sequencing project cannot fill a band.
Not for medical use."""
import hashlib, os, sys
import numpy as np
_H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _H)
assert hashlib.sha256(open(os.path.join(_H, 'dcf_select_v2.py'), 'rb').read()).hexdigest() == \
    '631906adb50eee31b9f19aa7bef6b50a77b9d78089f853fac4a92a700b385107', 'dcf_select_v2.py changed - abort'
import dcf_select_v2 as V2

scan_candidates = V2.scan_candidates
resolve_sequence_accession = V2.resolve_sequence_accession
efetch_acc = V2.efetch_acc


def select_random(cands, bands, n, log, seed, exclude=V2.TABLE4, resolver=None):
    """Like V2.select_checked, but walks each band's genus pool in a seeded random order."""
    resolver = resolver or V2.resolve_sequence_accession
    seen_acc = V2.seen_accessions()
    pools = V2.select(cands, bands, None, log, exclude)
    picked = {}
    for band, pool in pools.items():
        pool = sorted(pool, key=lambda c: c['accession'])
        order = np.random.default_rng(seed).permutation(len(pool))
        take, skipped = [], []
        for i in order:
            if len(take) >= n: break
            c = pool[int(i)]
            sa = resolver(c['accession'])
            if sa and sa.split('.')[0].upper() in seen_acc:
                skipped.append({'accession': c['accession'], 'seq_accession': sa}); continue
            take.append(dict(c, seq_accession=sa))
        log[band]['taken'] = len(take); log[band]['skipped_seen_accession'] = skipped; log[band]['seed'] = seed
        picked[band] = take
    return picked
