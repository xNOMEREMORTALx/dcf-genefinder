#!/bin/sh
# DCF L4121 - HUVEC intact Hi-C (Manuscript 3, P1 lead 2), frozen runner. Gary NOMEREMORTAL Mason. MIT.
# Usage: sh dcf_huvec_L4121.sh GTF HUVEC_INTACT.bedpe.gz HUVEC_DILUTION.bedpe.gz TCELL_PEAKS.bed.gz TCELL_CHIAPET.bedpe.gz WORKDIR
set -e
GTF=$1; H=$2; HD=$3; PK=$4; CP=$5; W=$6; D=$(cd "$(dirname "$0")/.." && pwd)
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
" "$PK" "$CP" "$W/ref_peaks.bedpe.gz" "$W/ref_chiapet.bedpe.gz" "$D" "$H" "$HD"
run() { python3 -I $D/dcf_anchor.py --gtf "$GTF" --genes-file $GS/M3_$1.txt --exclude "$EX" --format all --seed 4121 --loops "$2" $3; }
for MAP in "$H" "$HD"; do
  echo "######## MAP $MAP"
  for SET in KPORE Kaux Kv nonKv ALL; do
    echo "== $SET peaks-both";   run $SET "$MAP" "--ref $W/ref_peaks.bedpe.gz --mode both"
    echo "== $SET chiapet-both"; run $SET "$MAP" "--ref $W/ref_chiapet.bedpe.gz --mode both"
    echo "== $SET all-loops";    run $SET "$MAP" ""
  done
done
echo END
