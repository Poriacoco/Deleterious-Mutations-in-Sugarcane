"""Use the project subsampling convention for every So and Ss sample, in group order."""
from pathlib import Path
import sys, numpy as np, csv
dat=Path(sys.argv[1])
x=np.memmap(dat/'xp.ad',mode='r',dtype='<f8').reshape(-1,152)
rs=np.random.RandomState(0)
def encode(d,f):
    out=np.empty((len(d),2*d.shape[1]),dtype='u1')
    out[:,::2]=48+d
    out[:,1::2]=32
    out[:,-1]=10
    out.tofile(f)
with open('so.geno','wb') as a,open('ss.geno','wb') as b,open('events.snp','w') as m, open(dat/'xp.ad.tsv') as src,open('kept.tsv','w') as out:
    out.write(src.readline())
    n=k=0
    prev=0
    for i in range(0,len(x),5000):
        p=x[i:i+5000]
        idx=p>=0
        d=np.full((len(p),152,2),9,dtype='u1')
        d[idx]=(rs.rand(idx.sum(),2)>=1-p[idx,None])
        d.sort(axis=2)
        d=d.reshape(len(p),304)
        keep=(d[:,98:]==0).any(axis=1)&(d[:,98:]==1).any(axis=1)
        encode(d[keep,:98],a)
        encode(d[keep,98:],b)
        for j in range(len(p)):
            line=next(src)
            row,pos,t,so,ss=line.rstrip().split('\t')
            assert int(so)>=40 and int(ss)>=83
            n+=1
            if not keep[j]:continue
            k+=1
            assert int(pos)>prev,"XP-CLR requires increasing coordinates, inspect duplicate anchors"
            prev=int(pos)
            m.write(f"E{row} 8 {int(pos)*1e-8:.8f} {pos} A C\n")
            out.write(line)
    assert src.readline()=='' and k>=100
print("XP candidates, retained, excluded (fixed Ss after subsampling)",n,k,n-k)
assert Path('so.geno').stat().st_size==k*98*2 and Path('ss.geno').stat().st_size==k*206*2
