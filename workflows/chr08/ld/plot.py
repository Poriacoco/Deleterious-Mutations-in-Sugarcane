import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
import numpy as np

def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
pop=['Sh','So','Ss']; colors=['#2065a8','#d87909','#128369']
panels=['SNP','ALL']
# Pool adjacent violators for a decreasing fit, weighted by valid pair counts.
def fit(y,w):
    stack=[]
    for i,(v,n) in enumerate(zip(y,w)):
        stack.append([i,i+1,v*n,n])
        while len(stack)>1 and stack[-2][2]/stack[-2][3]<stack[-1][2]/stack[-1][3]:
            a,b=stack[-2:]
            stack[-2:]=[[a[0],b[1],a[2]+b[2],a[3]+b[3]]]
    z=np.zeros(len(y))
    for start,end,s,n in stack:z[start:end]=s/n
    return z
def half_curve(x,y,w,bg):
    if len(x)<3 or not np.isfinite(bg):return None,'insufficient',None,None
    z=fit(y,w)
    if z[0]<=bg:return None,'no_excess',z,None
    target=(z[0]+bg)/2
    for i in range(1,len(x)):
        if z[i]<=target:
            return x[i-1]+(x[i]-x[i-1])*(z[i-1]-target)/(z[i-1]-z[i]),'crossed',z,target
    return None,'not_reached_in_1Mb',z,target
def render(fig,name):
    for ext in ['png','pdf']:fig.savefig(name+'.'+ext,dpi=160,bbox_inches='tight')
    plt.close(fig)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.edgecolor':'#778da2','text.color':'#173245','axes.labelcolor':'#173245'})
fig,grid=plt.subplots(3,2,figsize=(11,10),sharex=True,sharey=True,layout='constrained')
dists=[];fits=[]
for col,p in enumerate(panels):
    data=read(Path(p)/'decay.tsv');balanced=read(Path(p)/'balanced49.tsv')
    for g,color in zip(pop,colors):
        for j,panel in enumerate(['own','shared']):
            t=[r for r in data if r['Group']==g and r['Panel']==panel and int(r['Valid'])>=100]
            near=[r for r in t if int(r['HiInclusive'])<=1000000]
            far=[r for r in t if int(r['LoExclusive'])==5000000]
            bg=float(far[0]['MeanR2']) if far else np.nan
            x,y,w=[np.array([float(r[k]) for r in near]) for k in ['MeanBP','MeanR2','Valid']]
            v,status,z,cut=half_curve(x,y,w,bg)
            dists.append([p,panel,g,x[0] if len(x) else 'NA',z[0] if z is not None else 'NA',bg if far else 'NA',cut if cut is not None else 'NA',v if v is not None else 'NA',status])
            for i,r in enumerate(near):
                fits.append([p,panel,g,x[i],y[i],int(w[i]),z[i] if z is not None else 'NA'])
            ax=grid[j,col]
            ax.plot(x/1000,y,marker='o',ms=3,lw=1.35,color=color,label=g,alpha=.87)
            if v is not None:ax.scatter(v/1000,cut,s=38,marker='D',edgecolors=color,facecolors='white',lw=1.25,zorder=4)
        ax=grid[2,col]
        bins=sorted({(int(t['LoExclusive']),int(t['HiInclusive'])) for t in balanced if int(t['HiInclusive'])<=1000000})
        v=[]
        for low,high in bins:
            means=[float(t['MeanR2']) for t in balanced if t['Group']==g and int(t['Valid'])>=100 and int(t['HiInclusive'])==high]
            if means:v.append([(low+high)/2000,np.mean(means),min(means),max(means)])
        if v:
            x,mu,lo,hi=np.array(v).T
            ax.plot(x,mu,color=color,marker='o',ms=3,lw=1.35,label=g)
            if g!='So':ax.fill_between(x,lo,hi,color=color,alpha=.12,lw=0)
    for j,title in enumerate(['Group-specific markers','Shared markers','Shared markers, 49 per group']):
        ax=grid[j,col];ax.grid(alpha=.22)
        ax.set_title(('SNP' if col==0 else 'All biallelic')+'  /  '+title,loc='left',fontsize=10,weight='bold')
        ax.set_xscale('log');ax.set_xlim(.005,1100);ax.set_ylim(bottom=0)
        ax.set_xticks([.01,.1,1,10,100,1000],['0.01','0.1','1','10','100','1000'])
        if col==0:ax.set_ylabel('Mean AD-ratio $r^2$')
        if j==2:ax.set_xlabel('Anchor distance (kb, log scale)')
        if not j:ax.legend(frameon=False)
fig.suptitle('Chr08   |   LD decay   ·   Sh 237   So 49   Ss 103',weight='bold',fontsize=15)
render(fig,'Chr08.LD_decay')
for name,header,rows in [('half_decay.tsv','Dataset Panel Group FirstBP FitStart Background5to10Mb Target HalfBP Status',dists),
                         ('decay_fit.tsv','Dataset Panel Group MeanBP MeanR2 Valid IsotonicR2',fits)]:
    with open(name,'w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header.split());w.writerows(rows)
prune=read('pruning.tsv')
fig,axes=plt.subplots(1,2,figsize=(10.8,4.1),sharey=True,layout='constrained')
for col,p in enumerate(panels):
    t=[r for r in prune if r['Dataset']==p]
    ax=axes[col];y=np.arange(len(t))
    n=np.array([int(r['Input']) for r in t]);left=np.zeros(len(n))
    for k,c in zip(['Kept','LD','Overlap'],['#217d73','#a3bad5','#edaf4b']):
        a=100*np.array([int(r[k]) for r in t])/n
        ax.barh(y,a,left=left,label=k,color=c,height=.68)
        if k=='Kept':
            for i,x in enumerate(a):ax.text(101,i,f'{x:.1f}%',va='center',fontsize=9)
        left+=a
    ax.set_yticks(y,[r['Mode'] for r in t]);ax.set_xlim(0,122);ax.set_xticks([0,25,50,75,100])
    ax.set_xlabel('Share of input markers (%)');ax.set_title(p,loc='left',weight='bold')
    if col==1:ax.legend(ncol=3,loc='lower right',bbox_to_anchor=(1,1),frameon=False,fontsize=9)
axes[0].invert_yaxis()
fig.suptitle('Chr08   |   Marker retention by pruning rule',weight='bold')
render(fig,'Chr08.LD_pruning')
print('Wrote decay and pruning plots and half_decay.tsv')
