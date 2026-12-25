"""Companion figures from the stored tabular results, without changing the originals."""
from review import read,here,root,ds,gs
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
plt.rcParams.update({'pdf.fonttype':42,'font.size':10,'text.color':'#142e47','axes.labelcolor':'#274862','xtick.color':'#38536b','ytick.color':'#38536b','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b4c3cd'})
C=['#215ea1','#c9690c','#098470']
def output(fig,name):
    fig.savefig(here/(name+'.pdf'),bbox_inches='tight',pad_inches=.15)
    fig.savefig(here/(name+'.png'),bbox_inches='tight',pad_inches=.15,dpi=112)
    plt.close(fig)
def decay():
    half=read(root/'half_decay.tsv')
    fig,axes=plt.subplots(3,2,figsize=(11.7,10),sharex=True,sharey=True)
    fig.subplots_adjust(left=.09,bottom=.131,top=.886,wspace=.12,hspace=.28)
    fig.text(.09,.97,'Chr08     /     LD decay by marker set and sample size',fontsize=16,weight='bold')
    legend=[Line2D([],[],color=c,lw=2,marker='o',markersize=4,label=g) for g,c in zip(['Sh   237','So   49','Ss   103'],C)]
    legend.append(Line2D([],[],color='#40536a',ls='',marker='D',mfc='white',label='Half of excess above background'))
    fig.legend(handles=legend,ncol=4,loc='upper left',bbox_to_anchor=(.08,.955),frameon=False)
    for j,d in enumerate(ds):
        data=read(root/d/'decay.tsv')
        balanced=read(root/d/'balanced49.tsv')
        for i,panel in enumerate(['own','shared','balanced']):
            ax=axes[i,j]
            ax.grid(color='#e6edf1',linewidth=.7)
            ax.set_axisbelow(True)
            ax.set_xscale('log')
            ax.set_xticks([.01,.1,1,10,100,1000],['0.01','0.1','1','10','100','1,000'])
            ax.set_xlim(.006,1100)
            ax.set_ylim(0,.73)
            ax.set_yticks(np.arange(0,.71,.1))
            ax.minorticks_off()
            if j==0:ax.set_ylabel('Mean AD-ratio $r^2$')
            if i==2:ax.set_xlabel('Distance (kb, log scale)')
            title=['Group-specific sites','Sites shared across groups','Shared sites, 49 per group'][i]
            ax.set_title('ABCDEF'[2*i+j]+'    '+['SNP','All biallelic'][j]+'    ·    '+title,loc='left',weight='bold',fontsize=10.8,pad=7)
            for g,c in zip(gs,C):
                if i<2:
                    sub=[r for r in data if r['Group']==g and r['Panel']==panel and int(r['Valid'])>=100 and int(r['HiInclusive'])<=10**6]
                    x=[float(r['MeanBP'])/1000 for r in sub];y=[float(r['MeanR2']) for r in sub]
                    t=next(r for r in half if r['Dataset']==d and r['Panel']==panel and r['Group']==g)
                    ax.scatter(float(t['HalfBP'])/1000,float(t['Target']),s=30,marker='D',facecolors='white',edgecolors=c,lw=1.4,zorder=6)
                else:
                    grouped={}
                    for r in balanced:
                        if r['Group']!=g or int(r['Valid'])<100 or int(r['HiInclusive'])>10**6:continue
                        grouped.setdefault((int(r['LoExclusive'])+int(r['HiInclusive']))/2000,[]).append(float(r['MeanR2']))
                    x=sorted(grouped);y=[np.mean(grouped[k]) for k in x]
                    if g!='So':ax.fill_between(x,[min(grouped[k]) for k in x],[max(grouped[k]) for k in x],color=c,alpha=.2,lw=0)
                assert max(y)<.73
                ax.plot(x,y,color=c,lw=1.6,marker='o',ms=3)
    fig.text(.09,.052,'A–D use observed mean pair distances. Diamonds use the 5–10 Mb background and a monotone fit.',fontsize=9)
    fig.text(.09,.03,'E–F use bin midpoints. Shading spans 10 subsamples of Sh and Ss. So uses all 49 samples once.',fontsize=9)
    output(fig,'decay_full_scale')
def coverage():
    data=read(root/'pruning.tsv')
    fig,axes=plt.subplots(1,2,figsize=(11.8,4.9),sharey=True)
    fig.subplots_adjust(left=.19,right=.985,bottom=.195,top=.747,wspace=.08)
    fig.text(.035,.951,'Chr08     /     How many markers survived pruning?',fontsize=15,weight='bold')
    colors=['#117b70','#e4a439','#c7d6e7']
    names=['Kept, eligible for the rule','Kept, no group eligible','Removed by LD']
    fig.legend(handles=[Patch(color=c,label=s) for c,s in zip(colors,names)],ncol=3,loc='upper left',bbox_to_anchor=(.025,.916),frameon=False)
    for j,d in enumerate(ds):
        ax=axes[j]; t=[r for r in data if r['Dataset']==d]
        assert sum(int(r['Overlap']) for r in t)==0
        ax.set_title(['SNP','All biallelic'][j],loc='left',weight='bold')
        n=np.array([int(r['Input']) for r in t])
        a=np.array([int(r['Kept']) for r in t])
        b=np.array([int(r['NoEligibleAfterOverlap']) for r in t])
        yy=np.arange(6);left=0
        for c,w in zip(colors,[a-b,b,n-a]):
            val=100*w/n
            ax.barh(yy,val,left=left,height=.62,color=c)
            left+=val
        for i,v in enumerate(a):ax.text(102,i,f'{100*v/n[i]:.1f}%',va='center',fontsize=9.5)
        ax.set(xticks=[0,25,50,75,100],xlim=(0,121),yticks=yy,yticklabels=['Within 100 kb','Pooled 100 kb','Within 200 markers','Sh 200 markers','So 200 markers','Ss 200 markers'],xlabel='Share of input markers (%)')
    axes[0].invert_yaxis()
    fig.text(.035,.035,'Gold marks retained sites that met no group-specific LD criteria. Eligibility alone does not ensure a valid pair. No removals were attributed to overlap.',fontsize=8.7)
    output(fig,'pruning_support')
decay()
coverage()
