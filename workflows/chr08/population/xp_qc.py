"""Validate the XP grid and GenWin segmentation and report descriptive ranks."""
from pc_qc import *
d=Path(sys.argv[1]);gw=Path(sys.argv[2])
assert (d/'XP_DONE').is_file() and (gw/'GENWIN_DONE').is_file()
a=np.loadtxt(d/'so-ss.Chr08.xpclr')
chrom,grid,n,bp,morgan,score,sel=a.T
mask=np.loadtxt(d/'grid.audit.tsv',skiprows=1)[:,2].astype(bool)
x=bp/1e6
pos=np.loadtxt(d/'events.snp',usecols=(3,),dtype=np.int64)
assert np.all(np.diff(pos)>0)
count=np.searchsorted(pos,bp+250000,side='right')-np.searchsorted(pos,bp-250000,side='left')
assert np.array_equal(np.minimum(100,count),n)
assert np.isfinite(score).all() and np.min(score)>-1e-6
af=[]
for g,N in [('so',98),('ss',206)]:
    m=np.memmap(d/(g+'.geno'),mode='r',dtype='u1').reshape(len(pos),2*N)
    p=[]
    for i in range(0,len(m),20000):
        z=m[i:i+20000,::2]-48
        assert np.all((z<=1)|(z==9)) and np.all((z[:,0::2]==9)==(z[:,1::2]==9))
        nn=np.sum(z<2,axis=1)
        assert nn.min()>=(80 if g=='so' else 166)
        p.extend(np.sum(z==1,axis=1)/nn)
    af.append(np.array(p))
so,ss=af
assert ((ss>0)&(ss<1)).all()
w0=np.mean((so-ss)**2/(ss*(1-ss)))
assert abs(float((d/'part0.out').read_text().split('w:')[1].split()[0])-w0)<5.1e-7
print('w',w0,'target fixed',sum((so==0)|(so==1)),'max gap grids',sum(mask),'grid N<100',sum(n<100))
raw=read(gw/'so-ss.Chr08.xpclr.spline')
rows=[]
for r in raw:
    lo=float(r['WindowStart']);hi=float(r['WindowStop'])
    l=np.searchsorted(bp,lo,side='left');h=np.searchsorted(bp,hi,side='right')
    if l==h:
        assert int(r['SNPcount'])==0;continue
    v=score[l:h]; k=l+np.argmax(v)
    assert int(r['SNPcount'])==len(v) and abs(float(r['MeanY'])-v.mean())<1e-7
    ww=float(r['Wstat'])
    assert abs(ww-(v.mean()-score.mean())/np.sqrt(np.var(score,ddof=1)/len(v)))<1e-6
    rows.append(dict(Start_bp=lo,End_bp=hi,GridCount=len(v),MeanXP=v.mean(),Wstat=ww,PeakBP=int(bp[k]),PeakScore=score[k],MinMarkers=int(min(n[l:h])),MaskedGrids=int(mask[l:h].sum())))
rows.sort(key=lambda r:-r['Wstat'])
write('XPCLR.GenWin.ranked.tsv',rows)
print('GenWin total and nonempty',len(raw),len(rows),'Top 3 by Wstat',rows[:3])
print('grid peak',a[score.argmax()])
fig,axes=plt.subplots(3,1,figsize=(12.8,8),sharex=True,gridspec_kw={'height_ratios':[1.5,1.3,.6]})
fig.subplots_adjust(hspace=.38,left=.09,right=.97,top=.85,bottom=.15)
fig.text(.055,.96,'Chr08    /    XP-CLR in So relative to Ss',weight='bold',size=18)
fig.text(.055,.913,'Exploratory scan    •    Uniform 1 cM/Mb    •    AD-based diploid subsampling    •    1 kb grid    •    0.005 Morgan windows',size=10.5)
for ax in axes:
    ax.set_xlim(0,62.76);ax.axvspan(x[mask].min(),x[mask].max(),color='#DFAD51',alpha=.55,lw=0)
    ax.grid(axis='y',color='#E2EBF0')
ax=axes[0]
ax.scatter(x[~mask],np.maximum(score[~mask],0),s=2,c='#3E769F',lw=0,alpha=.8,rasterized=True)
k=score.argmax()
ax.scatter(x[k],score[k],c='#B44723',s=24,zorder=3)
ax.annotate(f"Grid maximum    {x[k]:.3f} Mb   ·   {score[k]:.1f}",(x[k],score[k]),xytext=(16,0),textcoords='offset points',va='center',color='#9C3F19')
ax.set(ylabel='XP-CLR',ylim=(0,score.max()*1.14))
ax=axes[1]
mid=np.array([(r['Start_bp']+r['End_bp'])/2e6 for r in rows])
z=np.array([r['Wstat'] for r in rows])
ax.axhline(0,color='#8b9baa',lw=.8)
ax.scatter(mid,z,s=5,c='#087A76',alpha=.76,lw=0,rasterized=True)
ax.scatter(mid[:3],z[:3],s=17,c='#b44723',zorder=3)
ax.set_ylabel('GenWin W')
ax.annotate(f"Highest W    {mid[0]:.3f} Mb",(mid[0],z[0]),xytext=((13 if mid[0]<45 else -150),0),textcoords='offset points',va='center',color='#9C3F19')
ax.set_ylim(z.min()-1,z.max()*1.16)
ax=axes[2]
ax.plot(x,n,c='#3E769F',lw=.9)
ax.set(ylabel='Markers',ylim=(0,110),yticks=[0,50,100],xlabel='Chr08 position (Mb)')
fig.text(.06,.045,'Gold marks the longest gap in retained anchors. The original algorithm assigns zero there. Orange points show descriptive maxima or top ranks.',size=10)
fig.text(.06,.018,'The GenWin count refers to grid points, not unique variants. W ranks windows within Chr08 and is not a calibrated P value.',size=10)
save(fig,'07_xpclr')
