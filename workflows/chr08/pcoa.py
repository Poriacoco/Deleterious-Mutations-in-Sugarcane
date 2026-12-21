import csv, json
from pathlib import Path
from itertools import combinations_with_replacement
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def read(tab):
    with open(tab,encoding='utf-8-sig') as f:
        yield from csv.DictReader(f,delimiter='\t')

ids=Path('samples.txt').read_text().splitlines()
n=len(ids)
index={s:i for i,s in enumerate(ids)}
assert n==len(index)==390
names=['Cultivar','Officinarum','Wild','Srob']
labels=['Cultivar (Sh)','Officinarum (So)','Wild (Ss)','Srob']
grp=list(read('Population.list'))
mapping={r['IID']:r['Group'].strip() for r in grp}
assert len(grp)==n and set(mapping)==set(ids)
groups=np.array([mapping[s] for s in ids])
assert [sum(groups==g) for g in names]==[237,49,103,1]
qc=list(read('sample_qc.tsv'))
assert [r['IID'] for r in qc]==ids
called=np.array([int(r['Called']) for r in qc])
missing=np.array([float(r['MissingRate']) for r in qc])
depth=np.array([float(r['MeanDP']) for r in qc])
assert np.allclose(missing,1-called/644671)
D=np.zeros((n,n))
N=np.diag(called)
for r in read('pairs.tsv'):
    i=index[r['IID1']];j=index[r['IID2']]
    k=int(r['Shared']);dist=float(r['Distance'])
    assert i<j and N[i,j]==0 and 0<k<=min(called[i],called[j])
    assert abs(float(r['SumAbsDiff'])/k-dist)<1e-12
    D[i,j]=D[j,i]=dist
    N[i,j]=N[j,i]=k
assert N.min()>0 and np.isfinite(D).all() and D.min()>=0 and D.max()<=1
for fn,arr,fmt in [('distance.tsv',D,'%.15g'),('shared_sites.tsv',N,'%d')]:
    with open(fn,'w') as f:
        print('IID',*ids,sep='\t',file=f)
        for s,row in zip(ids,arr):
            print(s,*(fmt%v for v in row),sep='\t',file=f)
# Classical PCoA, no additive correction, like cmdscale(add=FALSE).
sq=D**2
B=-0.5*(sq-sq.mean(0)[None,:]-sq.mean(1)[:,None]+sq.mean())
val,V=np.linalg.eigh(B)
val=val[::-1];V=V[:,::-1]
assert np.allclose((V*val)@V.T,B,atol=1e-10)
tol=max(1.,val[0])*1e-12
pos=val>tol;neg=val < -tol
assert pos.sum()>=2
frac=np.maximum(val,0)/val[pos].sum()
frac[~pos]=0
m=min(int(pos.sum()),20)
X=V[:,:m]*np.sqrt(val[:m])
for i in range(m):
    if X[np.argmax(abs(X[:,i])),i]<0:X[:,i]*=-1
with open('eigenvalues.tsv','w') as f:
    print('Axis','Eigenvalue','PositiveShare',sep='\t',file=f)
    for j,(v,p) in enumerate(zip(val,frac)):print(j+1,v,p,sep='\t',file=f)
with open('coordinates.tsv','w') as f:
    print('IID','Group','Called','MissingRate','MeanDP',*['PCo'+str(j+1) for j in range(m)],sep='\t',file=f)
    for i,s in enumerate(ids):print(s,groups[i],called[i],missing[i],depth[i],*X[i],sep='\t',file=f)
ii,jj=np.triu_indices(n,1)
with open('group_distances.tsv','w') as f:
    print('Group1','Group2','Pairs','Mean','Median','P05','P95','MedianShared',sep='\t',file=f)
    for a,b in combinations_with_replacement(names,2):
        mask=((groups[ii]==a)&(groups[jj]==b))|((groups[ii]==b)&(groups[jj]==a))
        vals=D[ii[mask],jj[mask]]
        if not len(vals):
            print(a,b,0,*(['NA']*5),sep='\t',file=f)
            continue
        print(a,b,len(vals),vals.mean(),np.median(vals),*np.quantile(vals,[.05,.95]),
              np.median(N[ii[mask],jj[mask]]),sep='\t',file=f)
def corr(x,y):
    return float(np.corrcoef(x,y)[0,1]) if np.std(y)>1e-12 else None
report=dict(n=n,sites=644671,pairs=len(ii),shared_min=int(N[ii,jj].min()),
    shared_median=float(np.median(N[ii,jj])),shared_max=int(N[ii,jj].max()),
    positive_axes=int(pos.sum()),negative_axes=int(neg.sum()),
    negative_abs_fraction=float(-val[neg].sum()/abs(val).sum()),
    GOF_2D_absolute=float(val[:2].sum()/abs(val).sum()),
    GOF_2D_positive=float(frac[:2].sum()),
    PCo1_positive=float(frac[0]),PCo2_positive=float(frac[1]),
    correlations={f'PCo{j+1}':dict(missing=corr(X[:,j],missing),depth=corr(X[:,j],depth)) for j in range(2)})
Path('diagnostics.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
def style(ax):
    ax.axhline(0,color='#d9e2e7',lw=.7,zorder=0)
    ax.axvline(0,color='#d9e2e7',lw=.7,zorder=0)
    ax.set_xlabel(f'PCo1 ({100*frac[0]:.2f}%)')
    ax.set_ylabel(f'PCo2 ({100*frac[1]:.2f}%)')
    ax.set_aspect('equal',adjustable='datalim')
    ax.margins(.10)
fig,ax=plt.subplots(figsize=(8.6,6.3),layout='constrained')
for g,label,color,sym in zip(names,labels,['#2061a5','#c26713','#148270','#9847b5'],['o','^','s','D']):
    use=groups==g
    ax.scatter(*X[use,:2].T,s=32,c=color,marker=sym,alpha=.8,edgecolors='white',
               linewidths=.4,label=f'{label}  n={use.sum()}')
style(ax)
ax.legend(loc='upper center',bbox_to_anchor=(.5,-.12),frameon=False,ncol=4,fontsize=9)
ax.set_title('Chr08  |  Genetic distance PCoA',loc='left',weight='bold',pad=14,fontsize=15)
ax.set_title(f"{report['sites']:,} biallelic markers",loc='right',color='#415871',pad=14)
for ext in ['pdf','png']:fig.savefig('Chr08.PCoA.'+ext,dpi=300)
plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(11.5,4.8),layout='constrained')
for ax,color,label in zip(axes,[100*missing,depth],['Missing calls (%)','Mean DP of valid calls']):
    im=ax.scatter(*X[:,:2].T,c=color,s=19,cmap='viridis',alpha=.9)
    style(ax)
    ax.set_title(label,loc='left')
    fig.colorbar(im,ax=ax,shrink=.75)
fig.savefig('Chr08.PCoA.QC.pdf')
plt.close(fig)
print(json.dumps(report,indent=2))
