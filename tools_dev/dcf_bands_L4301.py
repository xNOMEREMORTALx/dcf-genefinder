"""dcf_sdelta_L4293.py - DCF L4289 harness (leads E77, E78): is the GC-rich --draft switch excess driven by
homopolymer OPPORTUNITY, by the run's base, or by a genome-level property of the coding model?
Gary NOMEREMORTAL Mason. Genomes fetched by organism name, then identified and accepted BY CONTENT only."""
import re, os, sys, json, time, subprocess, urllib.request, urllib.parse
sys.path.insert(0, '/home/claude/dcf-genefinder')
import numpy as np
import dcf_genefinder_mobile as _G
from collections import Counter
GF = '/home/claude/dcf-genefinder/dcf_genefinder_mobile.py'
E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
# Two NARROW GC bands. Within a band GC barely varies, so any ordering left is not inherited from GC.
ORGS = [# GC-rich band, target 0.63-0.76. 20 requested so that >=10 survive (L4297 got 6 of 14).
        'Acidothermus cellulolyticus', 'Brachybacterium faecium', 'Geodermatophilus obscurus',
        'Modestobacter marinus', 'Blastococcus saxobsidens', 'Brevundimonas subvibrioides',
        'Sphingopyxis alaskensis', 'Phenylobacterium zucineum', 'Kribbella flavida',
        'Nakamurella multipartita', 'Intrasporangium calvum', 'Beutenbergia cavernae',
        'Xylanimonas cellulosilytica', 'Sanguibacter keddieii', 'Isoptericola variabilis',
        'Cellulosimicrobium cellulans', 'Rathayibacter tritici', 'Agromyces aureus',
        'Novosphingobium aromaticivorans', 'Sphingomonas wittichii',
        # AT-rich band, target 0.28-0.43. Table-4 genera excluded by design (--draft is table 11 only).
        'Orientia tsutsugamushi', 'Neorickettsia risticii', 'Haemophilus influenzae',
        'Pasteurella multocida', 'Capnocytophaga canimorsus', 'Elizabethkingia anophelis',
        'Gallibacterium anatis', 'Bibersteinia trehalosi', 'Glaesserella parasuis',
        'Aggregatibacter actinomycetemcomitans', 'Bergeyella zoohelcum', 'Weeksella virosa',
        'Chryseobacterium indologenes', 'Tannerella forsythia', 'Prevotella intermedia',
        'Butyrivibrio proteoclasticus', 'Coprococcus comes', 'Roseburia intestinalis',
        'Lachnospira eligens', 'Fusicatenibacter saccharivorans']
SEEN = '/home/claude/dcf-genefinder/seen_names.txt'
def _get(u, timeout=120, tries=4):
    last = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(u, timeout=timeout) as r: return r.read()
        except Exception as e:
            last = e; time.sleep(2.0 * (2 ** k))      # 2, 4, 8, 16 s
    raise last
def esearch(org):
    q = '%s[Organism] AND complete genome[Title] AND refseq[filter]' % org
    u = E + 'esearch.fcgi?db=nuccore&retmax=6&term=' + urllib.parse.quote(q)
    return re.findall(r'<Id>(\d+)</Id>', _get(u).decode())
def efetch(uid, path):
    u = E + 'efetch.fcgi?db=nuccore&id=%s&rettype=gbwithparts&retmode=text' % uid
    open(path, 'wb').write(_get(u, timeout=600))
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
    for org in ORGS:
        try:
            ids = esearch(org); time.sleep(1.5)
        except Exception as e:
            dropped.append([org, 'esearch failed: %s' % e]); continue
        got = False
        for uid in ids:
            p = os.path.join(wd, 'u%s.gb' % uid)
            try:
                efetch(uid, p); time.sleep(1.5)
            except Exception as e:
                dropped.append([org, 'efetch %s failed: %s' % (uid, e)]); continue
            info = ident(p)
            if info is None: dropped.append([org, 'uid %s failed content checks' % uid]); continue
            seen, g = genus_seen(info['definition'])
            if seen: dropped.append([org, 'genus %s is SEEN - dropped, not swapped' % g]); continue
            r = analyse(info, wd, 'u%s' % uid); rows.append(r)
            print(json.dumps(r), flush=True); got = True; break
        if not got: dropped.append([org, 'no usable record'])
    json.dump({'rows': rows, 'dropped': dropped}, open(sys.argv[2], 'w'), indent=1)
    print('dropped:', json.dumps(dropped))
