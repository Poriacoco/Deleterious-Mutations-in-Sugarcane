from common import *
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
a=stage/'analysis'; b=stage/'run'; q=stage/'qc'
rows=read(b/'coordinates.tsv')
codes=list(labels)
C=['#1565ac','#d87706','#09846d','#9847b5']
symbols=['o','^','s','D']
g=np.array([codes.index(inverse[t['Group']]) for t in rows])
groups=[np.where(g==i)[0] for i in range(4)]
x,y,dp,miss=np.array([[float(t[k]) for t in rows] for k in ['PCo1','PCo2','MeanDP','MissingRate']])
flag=np.array([i for i,t in enumerate(rows) if t['IID'] in {s['IID'] for s in read(a/'review.tsv')}])
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.edgecolor':'#93a0ab','axes.labelcolor':'#23384b','text.color':'#132a3c','xtick.color':'#486070','ytick.color':'#486070'})
def finish(fig,path,res=130):
    fig.savefig(str(path)+'.pdf',bbox_inches='tight')
    fig.savefig(str(path)+'.png',bbox_inches='tight',dpi=res)
    plt.close(fig)
def scatter(ax,x,y,j,size=24,full=False):
    ix=groups[j]
    title=(list(labels.values())[j]+'  ('+codes[j]+')') if full and j!=3 else codes[j]
    ax.scatter(x[ix],y[ix],color=C[j],marker=symbols[j],s=size if j!=3 else 64,alpha=.8 if j!=3 else 1,edgecolor='white',linewidth=.4,label=f'{title}   {len(ix)}')
def grid(ax):
    ax.grid(color='#e3ebf0',lw=.7)
    ax.set_axisbelow(True)
def main(ax,full=False):
    grid(ax)
    for j in range(4):scatter(ax,x,y,j,36 if full else 27,full)
    ax.set(xlabel='PCo1  (58.29%)',ylabel='PCo2  (3.48%)',xlim=(-.145,.22),ylim=(-.054,.084))
    if full:ax.set_aspect('equal',adjustable='box')
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.185),ncol=4,frameon=False,fontsize=9,columnspacing=1.15,handletextpad=.3)
fig,ax=plt.subplots(figsize=(9.5,5.6))
main(ax,True)
ax.set_title('Chr08    /    Genetic distance PCoA',loc='left',weight='bold',pad=14,fontsize=14)
ax.set_title('390 samples   ·   644,671 markers',loc='right',pad=14,fontsize=10)
finish(fig,b/'Chr08.PCoA',280)
fig,(ax,bx)=plt.subplots(1,2,figsize=(11.5,4.9),gridspec_kw={'width_ratios':[1.55,1]})
fig.subplots_adjust(wspace=.28,bottom=.25,top=.85)
main(ax)
ax.scatter(x[flag],y[flag],s=64,facecolors='none',edgecolors='#24323d',linewidth=.9)
ax.set_title('A    Chr08    /    390 samples',loc='left',pad=13,weight='bold')
bx.set_title('B    Pairwise AD distance',loc='left',pad=13,weight='bold')
dist=read(b/'group_distances.tsv')
ticks=[]
for y0,k in enumerate([0,4,7,1,2,5,3,6,8]):
    line=dist[k]
    ticks.append(inverse[line['Group1']]+' – '+inverse[line['Group2']])
    col='#556d85' if y0<3 else ('#923e56' if y0<6 else C[3])
    l,h,mu=[float(line[f]) for f in ('P05','P95','Mean')]
    bx.plot([l,h],[y0]*2,color=col,lw=3,solid_capstyle='round')
    bx.scatter(mu,y0,color=col,s=48,edgecolor='white',zorder=4)
    bx.text(h+.008,y0,f'{mu:.3f}',va='center',fontsize=9)
bx.set(ylim=(8.6,-.6),xlim=(.078,.40),yticks=range(9),yticklabels=ticks,xlabel='Mean and 5th to 95th percentiles')
for k in (2.5,5.5):bx.axhline(k,color='#c6d1d9',ls='--')
bx.grid(axis='x',color='#e7edf2')
fig.text(.125,.027,'Circles mark discordant 5-neighbour majorities. Srob has one sample and is excluded from the within-group assessment.',fontsize=9,color='#465f72')
finish(fig,a/'structure',110)
fig,axes=plt.subplots(2,3,figsize=(11,6.3),sharey='row')
fig.subplots_adjust(wspace=.16,hspace=.56,bottom=.15,top=.85)
for j,ix in enumerate(groups[:3]):
    for k,z in enumerate([dp,100*miss]):
        ax=axes[k,j];grid(ax);scatter(ax,z,y,j)
        t=np.intersect1d(flag,ix)
        ax.scatter(z[t],y[t],s=58,facecolors='none',edgecolors='#24323d',linewidth=.8)
        xx=np.quantile(z[ix],[.02,.98])
        ax.plot(xx,np.polyval(np.polyfit(z[ix],y[ix],1),xx),color='#24323d',lw=1.2)
        ax.set_title('r = %+.3f'%np.corrcoef(z[ix],y[ix])[0,1],fontsize=10,pad=5)
        ax.set_xlabel(['Mean DP of valid calls','Missing calls (%)'][k])
        if j==0:ax.set_ylabel('PCo2')
        if k==0:ax.text(.5,1.20,f'{codes[j]}    n = {len(ix)}',transform=ax.transAxes,color=C[j],weight='bold',fontsize=12,ha='center')
fig.text(.125,.023,'Within-group linear fits. Circles mark discordant 5-neighbour majorities. No fit for Srob (n = 1).',fontsize=9)
finish(fig,a/'qc',110)
qr={t['Sample']:t for t in read(q/'Chr08.sample_qc.tsv')}
def vals(k):return np.array([float(qr[t['IID']][k]) for t in rows])
fig,axes=plt.subplots(2,3,figsize=(14.5,8),layout='constrained')
rng=np.random.default_rng(8)
for ax,k,title,scale in zip(axes[0],['MissingRate','MedianDP','HetRate'],['Missing GT (%)','Median depth','Heterozygous GT (%)'],[100,1,100]):
    for j,ix in enumerate(groups):
        v=vals(k)[ix]*scale
        if j!=3:ax.boxplot(v,positions=[j],widths=.53,showfliers=False,medianprops={'color':'black'})
        ax.scatter(j+rng.uniform(-.16,.16,len(v))*(j!=3),v,s=12 if j!=3 else 45,alpha=.7,color=C[j],marker=symbols[j])
    ax.set_xticks(range(4),codes);ax.set_xlim(-.5,3.5);ax.set_title(title)
for ax,k,title in zip(axes[1,:2],['MissingRate','HetRate'],['Missing GT (%)','Heterozygous GT (%)']):
    for j in range(4):scatter(ax,vals('MeanDP'),100*vals(k),j,16)
    ax.set(xlabel='Mean depth of called GT',ylabel=title)
axes[1,0].legend(fontsize=8)
ax=axes[1,2]
for j,ix in enumerate(groups):
    t=np.array([sum(vals(k)[ix]) for k in ('GQ20_29','GQ30_39','GQ40_49','GQ50plus')])
    ax.bar(np.arange(4)+(j-1.5)*.2,100*t/t.sum(),.19,color=C[j])
ax.set_xticks(range(4),['20-29','30-39','40-49','50+'])
ax.set(xlabel='Genotype quality (GQ)',ylabel='Called GT (%)')
for ax in axes.flat:grid(ax)
fig.suptitle('Chr08   |   1,530,235 biallelic SNP records   |   390 samples',fontsize=16)
finish(fig,q/'Chr08.sample_qc',170)
print('Updated plots from fixed coordinates and sample QC values')
