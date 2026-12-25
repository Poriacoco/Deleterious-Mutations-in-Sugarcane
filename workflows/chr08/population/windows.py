"""Full-resolution group statistics from binary per-record summaries. Coordinates are BED."""
from pathlib import Path
import sys,gzip,csv
import numpy as np
D=Path(sys.argv[1])
P=Path(sys.argv[2])
assert len(sys.argv)==3
L=62755067
G=['Sh','So','Ss'];sizes=[237,49,103]
T=['SNP','Indel','MNP','Other']
pairs=[(0,1),(0,2),(1,2)]
stat=[('n','<i4'),('ac','<i4'),('sum','<f8'),('ss','<f8')]
dt=np.dtype([('pos','<i4'),('type','<i4'),('row','<i4'),('step','<i4'),('g',stat,(3,))])
assert dt.itemsize==88
a=np.memmap(D/'events.bin',mode='r',dtype=dt)
assert len(a)==1859255 and np.array_equal(a['row'],np.arange(1,len(a)+1))
assert np.all(np.diff(a['pos'])>=0)
pos=a['pos']-1
q=a['g']
n=q['n'].astype(float); ac=q['ac'].astype(float); s=q['sum'].copy(); ss=q['ss'].copy()
assert np.all((n>=0)&(n<=sizes)&(ac<=8*n)&(s<=n+1e-10)&(ss<=s+1e-10))
strong=(n>=np.ceil(np.array(sizes)*.8)).all(axis=1)
binid=pos//2000
N=(L+1999)//2000
def div(x,y):
    return np.divide(x,y,out=np.full_like(x,np.nan,dtype=float),where=y>0)
def table(path,cols):
    def fmt(x):
        if isinstance(x,(float,np.floating)):return 'NA' if not np.isfinite(x) else format(x,'.12g')
        return str(x)
    with open(path,'w') as f:
        f.write('\t'.join(cols)+'\n')
        for row in zip(*cols.values(),strict=True):
            f.write('\t'.join(map(fmt,row))+'\n')
def accum(mask):
    data={}
    def add(k,v):
        x=np.bincount(binid,weights=np.where(mask,v,0),minlength=N)
        data[k]=np.r_[0,np.cumsum(x)]
    add('Events',1)
    for i,t in enumerate(T):add(t,a['type']==i)
    for i,g in enumerate(G):
        add('Nsites_'+g,n[:,i]>0)
        add('N_ADsites_'+g,n[:,i]>1)
        add('Calls_'+g,n[:,i])
    for mode in ['8','AD']:
        total=8*n if mode=='8' else n
        alt=ac if mode=='8' else s
        den=total*(total-1)
        num=2*alt*(total-alt) if mode=='8' else 2*((n-1)*s-s*s+ss)
        num=np.where(den>0,np.maximum(num,0),0)
        pi=div(num,den)
        af=div(alt,total)
        for i,g in enumerate(G):
            add('Pi'+mode+'Num_'+g,num[:,i])
            add('Pi'+mode+'Den_'+g,den[:,i])
        for i,j in pairs:
            label=G[i]+'_'+G[j]
            ok=(den[:,i]>0)&(den[:,j]>0)
            hb=af[:,i]*(1-af[:,j])+af[:,j]*(1-af[:,i])
            hw=(pi[:,i]+pi[:,j])/2
            add('PairSites'+mode+'_'+label,ok)
            add('Fst'+mode+'Num_'+label,np.where(ok,hb-hw,0))
            add('Fst'+mode+'Den_'+label,np.where(ok,hb,0))
    return data
def stats(data,starts,ends):
    left=starts//2000; right=(ends+1999)//2000
    assert np.all((ends%2000==0)|(ends==L))
    v={k:t[right]-t[left] for k,t in data.items()}
    main={'Chrom':np.repeat('Chr08',len(starts)),'Start':starts,'End':ends}
    for t in ['Events']+T:main[t]=v[t]
    for g,size in zip(G,sizes):
        main['Nsites_'+g]=v['Nsites_'+g]
        main['CallRate_'+g]=div(v['Calls_'+g],v['Events']*size)
    for mode in ['8','AD']:
        for name,labels in [('Pi',G),('Fst',[G[i]+'_'+G[j] for i,j in pairs])]:
            for label in labels:
                num=v[name+mode+'Num_'+label]
                den=v[name+mode+'Den_'+label]
                main[name+mode+'_'+label]=div(num,den)
    return {**main,**{k:v[k] for k in v if k not in main}}
def diversity():
    root=Path('step06');root.mkdir(exist_ok=True)
    windows=[10000,100000,500000,1000000]
    for tag,mask in [('ALL',np.ones(len(a),dtype=bool)),('common80',strong)]:
        data=accum(mask)
        glob=stats(data,np.array([0]),np.array([L]))
        table(root/(tag+'.chr.tsv'),glob)
        print(tag,'pi8 fst8 piAD fstAD',[(k,round(t[0],6)) for k,t in glob.items() if k.startswith(('Pi8_','PiAD_','Fst8_','FstAD_'))])
        if tag=='ALL':validate(data,root)
        for w in windows:
            start=np.arange(0,L,w//5)
            end=np.minimum(start+w,L)
            actual=np.loadtxt(P/f'windows.{w}.bed',usecols=(1,2),dtype=int)
            assert np.array_equal(actual,np.c_[start,end])
            out=stats(data,start,end)
            table(root/f'{tag}.{w}.tsv',out)
def validate(data,root):
    with open(P/'reference.tsv') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    starts=np.array([int(r['start']) for r in rows]);ends=np.array([int(r['end']) for r in rows])
    x=stats(data,starts,ends)
    diff=[]
    with open(root/'piawka_check.tsv','w') as f:
        print("Start\tEnd\tField\tPiawka\tCalculated\tAbsDiff",file=f)
        for z,r in enumerate(rows):
            g=r['pop1']
            if r['stat']=='fst':
                groups=sorted((g,r['pop2']),key=G.index)
                k='Fst8_'+'_'.join(groups)
            elif r['stat']=='pi':k='Pi8_'+g
            elif r['stat']=='lines':k='Nsites_'+g
            else:raise ValueError(r)
            b=x[k][z]
            if r['value'] in ('NA','nan','-nan','.','NaN'):
                assert not np.isfinite(b) or (k.startswith('Nsites_') and b==0)
                continue
            val=float(r['value'])
            delta=abs(val-b)
            print(starts[z],ends[z],k,val,b,delta,sep='\t',file=f)
            assert np.isclose(b,val,rtol=5.1e-6,atol=1e-10),(r,k,b,delta)
            diff.append(delta)
    assert len(diff)>=550
    print("piawka compared",len(diff),"max diff",max(diff))
def intro():
    root=Path('step09');root.mkdir(exist_ok=True)
    valid=(a['step']==1)&np.all(n>0,axis=1)
    assert a['step'].sum()==644355
    print("Step09 input",a['step'].sum(),"valid",valid.sum(),"common80",(valid&strong).sum())
    af=div(s,n)
    sh,so,wild=af.T
    d1=wild*(1-sh)+(1-wild)*sh
    d2=so*(1-sh)+(1-so)*sh
    diff=d1-d2
    assert np.allclose(diff[valid],((wild-so)*(1-2*sh))[valid],atol=1e-12)
    with gzip.open(root/'sites.tsv.gz','wt',compresslevel=3) as f:
        print("Chrom\tPOS\tRow\tType\tSh_n\tSo_n\tSs_n\tSh_AF\tSo_AF\tSs_AF\tDxy_Ss_Sh\tDxy_So_Sh\tDelta\tCommon80",file=f)
        for k in np.flatnonzero(valid):
            print("Chr08",a['pos'][k],k+1,T[a['type'][k]],*q['n'][k],*(format(t,'.10g') for t in (sh[k],so[k],wild[k],d1[k],d2[k],diff[k])),int(strong[k]),sep='\t',file=f)
    st=np.arange(0,L,50000)
    x={'Chrom':np.repeat('Chr08',len(st)),'Start':st,'End':np.minimum(st+50000,L)}
    def total(mask,y=None):
        return np.bincount(pos[mask]//50000,weights=None if y is None else y[mask],minlength=len(st))
    x['Candidates']=total(a['step']==1)
    for tag,mask in [('',valid),('_common80',valid&strong)]:
        count=total(mask)
        x['Events'+tag]=count
        for key,y in [('Dxy_Ss_Sh',d1),('Dxy_So_Sh',d2),('Delta',diff)]:
            x[key+tag]=div(total(mask,y),count)
        print(tag,'N windows',len(st),'nonempty',sum(count>0),'negative',sum(x['Delta'+tag]<0),'positive',sum(x['Delta'+tag]>0),'event mean Dxy & delta',*(f'{np.mean(y[mask]):.8f}' for y in [d1,d2,diff]))
    for i,t in enumerate(T):x[t]=total(valid&(a['type']==i))
    for i,g in enumerate(G):x['CallRate_'+g]=div(total(valid,n[:,i]/sizes[i]),x['Events'])
    table(root/'Dxy.50000.tsv',x)
    assert x['Events'].sum()==valid.sum()
if __name__=='__main__':
    diversity()
    intro()
