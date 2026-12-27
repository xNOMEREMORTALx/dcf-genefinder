"""Synthetic composition-matched null genomes with ORFs and ZERO inserted frame switches.
Gary NOMEREMORTAL Mason. DCF L4281. Table 11 code: ATG/GTG/TTG start, TAA/TAG/TGA stop."""
import random
STOPS={'TAA','TAG','TGA'}
def seq_at_gc(n,gc,rng):
    g=gc/2; out=[]
    for _ in range(n): out.append(rng.choices('GCAT',[g,g,(1-gc)/2,(1-gc)/2])[0])
    return out
def make(n_bp, gc, seed, mean_gene=900, igr=120):
    rng=random.Random(seed); s=[]; pos=0
    while pos < n_bp:
        s += seq_at_gc(igr,gc,rng); pos += igr
        ncod=max(30,int(rng.gauss(mean_gene,250))//3)
        gene=[rng.choice(['ATG','GTG','TTG'])]
        for _ in range(ncod-2):
            while True:
                c=''.join(seq_at_gc(3,gc,rng))
                if c not in STOPS: break
            gene.append(c)
        gene.append(rng.choice(list(STOPS)))
        s += list(''.join(gene)); pos += 3*ncod
    return ''.join(s[:n_bp])
if __name__=='__main__':
    import sys,time
    t=time.time(); S=make(int(sys.argv[1]), float(sys.argv[2]), 1)
    print('generated',len(S),'bp GC=%.3f'%((S.count('G')+S.count('C'))/len(S)),'in %.1fs'%(time.time()-t))
    open(sys.argv[3],'w').write('>null_gc%s\n'%sys.argv[2]+'\n'.join(S[i:i+70] for i in range(0,len(S),70))+'\n')
