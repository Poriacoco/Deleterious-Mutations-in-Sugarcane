"""Calculate physical radii for the original unpruned, position-sorted marker sets."""
from pathlib import Path
import gzip,csv,sys
from array import array
import numpy as np
import os
here=Path.cwd()
d=sys.argv[1]
base=Path(os.environ["LD_RUN"]).resolve()/d
def keypos(name):
    with gzip.open(base/(name+'.keys.tsv.gz'),'rt') as f:
        return {int(line.split('\t',2)[1]) for line in f}
kept=keypos('within100kb')
pools={g:array('i') for g in ('All','Sh','So','Ss')}
sub={tag:[array('i') for _ in range(4)] for tag in ('eligible','not_eligible')}
with gzip.open(base/'markers.tsv.gz','rt') as f:
    h=next(f).rstrip().split('\t')
    assert [h[j] for j in [9,13,17,21]]==['PruneInput','Sh_Decay','So_Decay','Ss_Decay']
    for line in f:
        z=line.split('\t')
        pos=int(z[1])
        for tag,col in zip(pools,(9,13,17,21)):
            if z[col]=='1':pools[tag].append(pos)
        if z[9]=='1' and pos in kept:
            group='eligible' if '1' in (z[13],z[17],z[21]) else 'not_eligible'
            for arr,col in zip(sub[group],(22,10,14,18)):arr.append(int(z[col]))
assert sum(len(v[0]) for v in sub.values())==len(kept)
out=[]
for group,a in pools.items():
    a=np.array(a)
    assert np.all(np.diff(a)>=0)
    spans=(a[200:]-a[:-200])/1000
    out.append([d,group,len(a),*np.quantile(spans,[.05,.5,.95]),(spans>100).mean()])
    print(out[-1])
with (here/(d+'_radius.tsv')).open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['Dataset','Panel','Markers','P05_kb','Median_kb','P95_kb','Fraction_gt100kb']);w.writerows(out)
with (here/(d+'_support.tsv')).open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['Dataset','Mask','Group','Retained','MeanCallRate','P05','Median','P95'])
    for group,ns in sub.items():
        for g,n,N in zip(pools,ns,[389,237,49,103]):
            vals=np.array(n)/N
            w.writerow([d,group,g,len(n),vals.mean(),*np.quantile(vals,[.05,.5,.95])])
            print(group,g,len(n),round(vals.mean(),4),round(float(np.median(vals)),4))
