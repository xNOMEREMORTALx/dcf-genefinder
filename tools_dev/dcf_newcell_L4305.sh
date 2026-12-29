#!/bin/sh
# DCF L4305 - two unseen ENCODE intact Hi-C maps (Manuscript 3 tissue pattern), frozen runner. Gary NOMEREMORTAL Mason. MIT.
# Same method as L4121 (dcf_anchor.py unchanged, references = T-cell 36 h CTCF peaks and ChIA-PET anchors, seed 4305).
# Usage: sh dcf_newcell_L4305.sh GTF TCELL_PEAKS.bed.gz TCELL_CHIAPET.bedpe.gz WORKDIR MAP1.bedpe.gz MAP2.bedpe.gz
set -e
GTF=$1; PK=$2; CP=$3; W=$4; shift 4; D=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$W"; GS=$D/genesets; EX=$(cat $GS/M3_pool_exclude.regex)
python3 -I -c "
import gzip,sys
sys.path.insert(0, sys.argv[5]); import dcf_anchor as A
o=gzip.open(sys.argv[3],'wt')
for l in gzip.open(sys.argv[1],'rt'):
    f=l.split('\t')
    if len(f)>=3 and f[1].isdigit(): o.write('\t'.join([f[0],f[1],f[2],f[0],f[1],f[2],'CTCF-ChIAPET'])+'\n')
o.close(); o=gzip.open(sys.argv[4],'wt')
for c1,s1,e1,c2,s2,e2 in A.read_loops(sys.argv[2],'top'):
    for c,s,e in ((c1,s1,e1),(c2,s2,e2)): o.write('\t'.join(map(str,[c,s,e,c,s,e,'CTCF-ChIAPET']))+'\n')
o.close()
for p in sys.argv[6:]:
    L=A.read_loops(p,'all'); print('QC map',p,'loops',len(L))
    for r in (sys.argv[3],sys.argv[4]):
        ov=A.ref_overlap([r]); print('QC   ref',r.split('/')[-1],'both-anchor loops kept',sum(1 for c1,s1,e1,c2,s2,e2 in L if ov(c1,s1,e1) and ov(c2,s2,e2)))
" "$PK" "$CP" "$W/ref_peaks.bedpe.gz" "$W/ref_chiapet.bedpe.gz" "$D" "$@"
run() { python3 -I $D/dcf_anchor.py --gtf "$GTF" --genes-file $GS/M3_$1.txt --exclude "$EX" --format all --seed 4305 --loops "$2" $3; }
for MAP in "$@"; do
  echo "######## MAP $MAP"
  echo "== KPORE peaks-both";   run KPORE "$MAP" "--ref $W/ref_peaks.bedpe.gz --mode both"
  echo "== KPORE chiapet-both"; run KPORE "$MAP" "--ref $W/ref_chiapet.bedpe.gz --mode both"
  echo "== KPORE all-loops";    run KPORE "$MAP" ""
  echo "== Kaux peaks-both";    run Kaux "$MAP" "--ref $W/ref_peaks.bedpe.gz --mode both"
  echo "== Kv peaks-both";      run Kv "$MAP" "--ref $W/ref_peaks.bedpe.gz --mode both"
  echo "== nonKv peaks-both";   run nonKv "$MAP" "--ref $W/ref_peaks.bedpe.gz --mode both"
done
echo END
