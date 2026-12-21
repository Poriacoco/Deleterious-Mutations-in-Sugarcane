from common import *
import itertools,json,statistics
import numpy as np
stage.mkdir(parents=True,exist_ok=False)
a=stage/'analysis'; b=stage/'run'; q=stage/'qc'
for folder in (a,b,q):folder.mkdir(exist_ok=True,parents=True)
meta={r['IID']:r for r in read(base/'crosswalk.tsv')}
codes=list(labels)
r=read(run/'coordinates.tsv')
ids=[x['IID'] for x in r];n=len(ids);idx=np.arange(n)
assert n==390==len(meta) and set(ids)==set(meta)
def retag(src,dest,field):
    rows=read(src)
    assert len(rows)==n and set(t[field] for t in rows)==set(meta)
    for t in rows:t['Group']=labels[meta[t[field]]['Group']]
    save(dest,list(rows[0]),[list(t.values()) for t in rows])
    return rows
retag(run/'coordinates.tsv',b/'coordinates.tsv','IID')
qr=retag(qc/'Chr08.sample_qc.tsv',q/'Chr08.sample_qc.tsv','Sample')
metrics='MissingRate MissingRate80 MeanDP MedianDP MedianGQ HetRate'.split()
def medians():
    for label in labels.values():
        arr=[t for t in qr if t['Group']==label]
        yield [label,len(arr),*[statistics.median(float(t[k]) for t in arr) for k in metrics]]
save(q/'Chr08.group_medians.tsv',['Group','Samples',*metrics],medians())
g=np.array([codes.index(meta[i]['Group']) for i in ids])
groups=[idx[g==j] for j in range(4)]
assert list(map(len,groups))==[237,49,103,1]
def matrix(name):
    rows=read(run/(name+'.tsv'))
    assert [t['IID'] for t in rows]==ids==list(rows[0])[1:]
    v=np.array([list(t.values())[1:] for t in rows],float)
    assert np.isfinite(v).all() and np.array_equal(v,v.T)
    return v
D=matrix('distance'); N=matrix('shared_sites')
dp,miss,x,y=np.array([[float(t[k]) for t in r] for k in ['MeanDP','MissingRate','PCo1','PCo2']])
assert np.allclose(miss,1-N.diagonal()/644671)
def corr(v,w):
    if len(v)<3 or min(v.std(),w.std())==0:return np.nan
    return np.corrcoef(v,w)[0,1]
def safe(t):
    return ['NA' if isinstance(u,float) and not np.isfinite(u) else u for u in t]
def out(file,h,t):save(a/(file+'.tsv'),h,map(safe,t))
pairs=list(itertools.combinations_with_replacement(range(4),2))
def pairidx(i,j,ix=idx):
    left=ix[g[ix]==i];right=ix[g[ix]==j]
    if i==j:
        u,v=np.triu_indices(len(left),1)
        return left[u],left[v]
    return np.repeat(left,len(right)),np.tile(right,len(left))
c=N.diagonal()
J=1-N/(c[:,None]+c[None,:]-N)
z=np.sqrt(c*(644671-c))
phi=(644671*N-c[:,None]*c[None,:])/np.outer(z,z)
dist=[];over=[];strata=[]
for i,j in pairs:
    u,v=pairidx(i,j);w=D[u,v];h=N[u,v];key=codes[i]+codes[j]
    dist.append([list(labels.values())[i],list(labels.values())[j],len(u),*([w.mean(),*np.quantile(w,[.5,.05,.95]),np.median(h)] if len(u) else ['NA']*5)])
    if len(u):
        over.append([key,np.median(h),np.median(J[u,v]),*[corr(w,s) for s in (J[u,v],h,abs(dp[u]-dp[v]),abs(miss[u]-miss[v]))]])
        strata.append([key,len(set(u)|set(v)),len(u),w.mean(),J[u,v].mean(),corr(w,J[u,v])])
assert sum(t[2] for t in dist)==75855
save(b/'group_distances.tsv','Group1 Group2 Pairs Mean Median P05 P95 MedianShared',dist)
out('overlap','Pair MedianShared MedianJaccardDistance rD_J rD_Shared rD_DeltaDP rD_DeltaMissing',over)
out('strata','Stratum Samples Pairs MeanD MeanJ rD_J',strata)
H=np.eye(4)[g]
def knn(d,ix=idx):
    sub=d[np.ix_(ix,ix)];np.fill_diagonal(sub,np.inf)
    near=ix[sub.argsort(axis=1)[:,:5]]
    v=H[near].sum(1).astype(int)
    return near,v,np.where(v.max(1)>=3,v.argmax(1),4)
near,vote,pred=knn(D)
_,jv,jp=knn(J);_,pv,pp=knn(-phi)
nm=np.array(codes+['Mix'])
mden=H.sum(0)-H
M=np.divide(D@H,mden,out=np.full_like(H,np.nan),where=mden>0)
own=M[idx,g];closest=M[:,:3].argmin(1)
def detail(i):
    iid=ids[i];o=meta[iid]
    return [iid,nm[g[i]],o['Match'],o['S5Row'],dp[i],miss[i],x[i],y[i],*M[i],nm[closest[i]],ids[near[i,0]],D[i,near[i,0]],*vote[i],nm[pred[i]]]
hdr='IID Group Match S5Row MeanDP MissingRate PCo1 PCo2 D_Sh D_So D_Ss D_Srob ClosestMean3 Nearest NearestD NN_Sh NN_So NN_Ss NN_Srob Majority5'
flag=idx[(g<3)&(g!=pred)]
out('samples',hdr,map(detail,idx))
out('review',hdr,map(detail,flag))
out('call_pattern','IID Group AD5 Jaccard5 Phi5 Phi_Sh Phi_So Phi_Ss Phi_Srob',
    ([iid,nm[g[i]],nm[pred[i]],nm[jp[i]],nm[pp[i]],*pv[i]] for i,iid in enumerate(ids)))
def resid(y,A):return y-A@np.linalg.lstsq(A,y,rcond=None)[0]
def r2(y,A):return 1-(resid(y,A)**2).sum()/((y-y.mean())**2).sum()
def rank(v):
    _,inv,c=np.unique(v,return_inverse=True,return_counts=True)
    return (c.cumsum()-(c+1)/2)[inv]
Q=np.column_stack([dp,miss]);W=np.column_stack([np.ones(n),Q])
stats=[];summ=[];ranks=[];models=[]
for code,sel in zip(['All',*codes],[idx,*groups]):
    for field,v in zip(['MeanDP','MissingRate','PCo1','PCo2','MeanD_own'],[dp,miss,x,y,own]):
        ix=sel[np.isfinite(v[sel])]
        w=v[ix]
        summ.append([code,field,len(w),*([w.mean(),*np.quantile(w,[0,.05,.5,.95,1])] if len(w) else ['NA']*6)])
        if field in ['MeanDP','MissingRate']:continue
        stats.append([code,field,*([corr(dp[ix],miss[ix]),corr(w,dp[ix]),corr(w,miss[ix]),r2(w,W[ix])] if len(w)>3 else ['NA']*4)])
        if field!='MeanD_own':
            ranks.append([code,field[-1],len(w),*[k for vv in (dp[ix],miss[ix]) for k in (corr(w,vv),corr(rank(w),rank(vv)))]])
for axis,v in enumerate((x,y),1):
    vr=resid(v,H);q0=resid(Q,H)
    rr=r2(v,H);s=r2(v,W);t=r2(v,np.column_stack([H,Q]))
    models.append([axis,corr(vr,q0[:,0]),corr(vr,q0[:,1]),rr,s,t,t-rr,(t-rr)/(1-rr),t-s])
out('summary','Group Variable N Mean Min Q05 Median Q95 Max',summ)
out('correlations','Group Outcome r_DP_Missing r_DP r_Missing R2_QC',stats)
out('models','Axis rDP_within rMissing_within R2_group R2_QC R2_both Gain_QC Residual_fraction Gain_group',models)
out('rank','Subset Axis N r_DP rho_DP r_Missing rho_Missing',ranks)
lo=np.zeros(n,bool);hi=lo.copy()
for ix in groups[:3]:
    lo[ix]=dp[ix]<np.quantile(dp[ix],.1);hi[ix]=miss[ix]>np.quantile(miss[ix],.9)
out('excluded','IID Group MeanDP MissingRate LowDP HighMissing',([ids[i],nm[g[i]],dp[i],miss[i],int(lo[i]),int(hi[i])] for i in idx[lo|hi]))
sens=[]
for tag,drop in [('base',lo&False),('lowDP',lo),('highMiss',hi),('either',lo|hi)]:
    ix=idx[~drop];pr=knn(D,ix)[2]
    sens.append([tag,*np.bincount(g[ix]),*[D[pairidx(i,j,ix)].mean() for i,j in pairs[:-1]],*[(pr[g[ix]==j]==j).mean() for j in range(3)]])
out('sensitivity',['Drop',*codes,*[codes[i]+codes[j] for i,j in pairs[:-1]],'MatchSh','MatchSo','MatchSs'],sens)
print('review',[(ids[i],nm[g[i]],nm[pred[i]]) for i in flag])
print('match',[int(sum(pred[ix]==i)) for i,ix in enumerate(groups)])
print('mean alternative',[(ids[i],nm[g[i]],nm[closest[i]]) for i in idx[(g<3)&(closest!=g)]])
print('group means',[(u,v,k,round(mu,6) if k else 'NA') for u,v,k,mu,*_ in dist])
print('sens',np.round(sens[-1][1:],5))
print('QC',[(z[0],z[1],np.round(z[3:5],4).tolist()) for z in stats if z[0]!='Srob' and z[1]!='MeanD_own'])
print('group r2',np.round(models,5))
