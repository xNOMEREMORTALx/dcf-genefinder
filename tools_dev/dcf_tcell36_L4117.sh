#!/bin/sh
# DCF L4117 - T-cell 36 h CTCF ChIA-PET, frozen runner. Gary NOMEREMORTAL Mason. MIT.
# Usage: sh dcf_tcell36_L4117.sh GTF LOOPS.bedpe.gz PEAKS.bed.gz WORKDIR
set -e
GTF=$1; LOOPS=$2; PEAKS=$3; W=$4; D=$(dirname "$0")/..
mkdir -p "$W"
EXCL='^(KCN|SCN[0-9]+A$|CACNA1|HCN[1-4]$|NALCN$|GRIN|ATP1A[1-4]$|ATP2A[1-3]$|ATP2B[1-4]$|CACNB[1-4]$|CACNA2D[1-4]$|CACNG[1-8]$|GRIA[1-4]$|GRIK[1-5]$|GRID[12]$)'
KPORE='^(KCN[ABCDFGHQSV][0-9]|KCNK[0-9]|KCNJ[0-9]|KCNMA1$|KCNN[0-9]|KCNT[0-9]|KCNU[0-9])'
KAUX='^(KCNAB|KCNE[0-9]|KCNIP|KCNMB|KCNRG$)'
ALL='^(KCN|SCN[0-9]+A$|CACNA1|HCN[1-4]$|NALCN$|GRIN|ATP1A[1-4]$|ATP2A[1-3]$|ATP2B[1-4]$)'
# peaks -> pseudo-loops (each peak paired with itself, tagged CTCF-ChIAPET) so --ref can read them
python3 -I -c "
import gzip,sys
o=gzip.open(sys.argv[2],'wt')
for l in gzip.open(sys.argv[1],'rt'):
    f=l.split('\t')
    if len(f)>=3 and f[1].isdigit(): o.write('\t'.join([f[0],f[1],f[2],f[0],f[1],f[2],'CTCF-ChIAPET'])+'\n')
" "$PEAKS" "$W/peakref.bedpe.gz"
# QC: share of top-28,270 loop anchors on a CTCF peak (gate >= 0.50)
python3 -I -c "
import sys; sys.path.insert(0, sys.argv[3]); import dcf_anchor as A
L=A.read_loops(sys.argv[1],'top'); ov=A.ref_overlap([sys.argv[2]])
k=sum(ov(c1,s1,e1)+ov(c2,s2,e2) for c1,s1,e1,c2,s2,e2 in L)
print('QC loops %d anchors_on_peak %.4f both_on_peak %.4f'%(len(L),k/(2*len(L)),sum(ov(c1,s1,e1) and ov(c2,s2,e2) for c1,s1,e1,c2,s2,e2 in L)/len(L)))
" "$LOOPS" "$W/peakref.bedpe.gz" "$D"
for SET in KPORE KAUX ALL; do
  eval RX=\$$SET
  echo "== T $SET unrestricted"
  python3 -I $D/dcf_anchor.py --gtf "$GTF" --regex "$RX" --exclude "$EXCL" --loops "$LOOPS" --format top --seed 4117
done
echo "== T5 KPORE both anchors on 36 h CTCF peaks"
python3 -I $D/dcf_anchor.py --gtf "$GTF" --regex "$KPORE" --exclude "$EXCL" --loops "$LOOPS" --format top --ref "$W/peakref.bedpe.gz" --mode both --seed 4117
echo END
