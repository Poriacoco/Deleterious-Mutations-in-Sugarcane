"""Summarise the four window sizes and 50kb Dxy contrast; no candidate cutoffs used."""
from pc_qc import *
st=Path(sys.argv[1]);root=st/'step06'
assert (st/'WINDOWS_DONE').is_file()
def num(rows,k):
    return np.array([np.nan if x[k]=='NA' else float(x[k]) for x in rows])
def pair(a,b):
    ok=np.isfinite(a)&np.isfinite(b)
    return corr(a[ok],b[ok])
def win(rows):
    return (num(rows,'Start')+num(rows,'End'))/2e6
def get(rows,metric,index,mode='8'):
    return num(rows,metric+mode+'_'+index)
F=['Sh_So','Sh_Ss','So_Ss']
C={**color,'Sh_So':'#74639F','Sh_Ss':'#247A88','So_Ss':'#BB5737'}
summary=[]; winresults=[]
for subset in ['ALL','common80']:
    row=read(root/f'{subset}.chr.tsv')[0]
    print(subset,[(k,v) for k,v in row.items() if k.startswith(('Events','Pi8_','Fst8_','PiAD_','FstAD_','CallRate_','Nsites_'))])
    summary.append({'Panel':subset,**row})
write('Pi_Fst.overall.tsv',summary)
fig,axes=plt.subplots(3,1,sharex=True,figsize=(13,9),gridspec_kw={'height_ratios':[1.4,1.4,.62]})
fig.subplots_adjust(hspace=.46,left=.08,right=.975,bottom=.135,top=.84)
fig.text(.05,.957,'Chr08    /    Diversity and population differentiation',size=18,weight='bold')
fig.text(.05,.91,'All biallelic events    •    500 kb windows    •    100 kb step    •    Uniform eight-unit dosage',size=11)
for w in [10000,100000,500000,1000000]:
    t=read(root/f'ALL.{w}.tsv');b=read(root/f'common80.{w}.tsv')
    x=win(t)
    valid=num(t,'End')-num(t,'Start')==w
    assert np.all(num(t,'Start')==np.arange(0,62755067,w//5))
    assert np.all(num(b,'Events')<=num(t,'Events'))
    for j,(key,names) in enumerate([('Pi',list(color)),('Fst',F)]):
        for idx in names:
            y=get(t,key,idx);yad=get(t,key,idx,'AD');y80=get(b,key,idx)
            ok=np.isfinite(y)&valid; m=np.nanargmax(np.where(valid,y,np.nan))
            winresults.append(dict(Width=w,Statistic=key,Comparison=idx,Total=len(t),Full=int(valid.sum()),DefinedFull=int(ok.sum()),Median=np.nanmedian(y[ok]),P05=np.nanquantile(y[ok],.05),P95=np.nanquantile(y[ok],.95),Max=y[m],MaxStart=t[m]['Start'],MaxEnd=t[m]['End'],MaxEvents=t[m]['Events'],MaxCommon80=y80[m],r_AD=pair(y[valid],yad[valid]),r_common80=pair(y[valid],y80[valid])))
            if w==500000:
                axes[j].plot(x[valid],y[valid],lw=1.45,label=idx.replace('_',' / '),color=C[idx])
    if w==500000:
        for tx,c,name in [(t,'#345B85','All events'),(b,'#BC6D2D','All groups ≥80% called')]:
            axes[2].plot(x[valid],num(tx,'Events')[valid]/1000,c=c,lw=1.35,label=name)
write('Pi_Fst.window_summary.tsv',winresults)
for i,ax in enumerate(axes):
    ax.set_xlim(0,62.76);ax.grid(axis='y',color='#e1e9f1')
    ax.legend(loc='lower right',bbox_to_anchor=(1,1.0),frameon=False,ncol=3,fontsize=10)
    ax.set_title(['A    Within groups','B    Between groups','C    Marker coverage'][i],loc='left',size=12,pad=9)
    ax.set_ylabel(['π per event','Hudson FST','Events (×1,000)'][i])
axes[-1].set_xlabel('Chr08 position (Mb)')
fig.text(.055,.038,'Each variant counts as one event at its start coordinate. Only complete windows are drawn. Event diversity uses available comparisons, not callable bases.',size=9.5)
save(fig,'06_pi_fst')
rows=read(st/'step09/Dxy.50000.tsv');xx=win(rows)
delta=num(rows,'Delta');z=num(rows,'Delta_common80');count=num(rows,'Events');strong=num(rows,'Events_common80')
same=np.isfinite(delta)&np.isfinite(z)
assert np.all(strong<=count) and np.allclose(delta,num(rows,'Dxy_Ss_Sh')-num(rows,'Dxy_So_Sh'),equal_nan=True)
stat=[]
for tag,k in [('ALL',''),('common80','_common80')]:
    a=num(rows,'Delta'+k);n=num(rows,'Events'+k);v=n>0
    avg=lambda key:np.average(num(rows,key+k)[v],weights=n[v])
    stat.append(dict(Panel=tag,Candidates=int(sum(num(rows,'Candidates'))),Events=int(n.sum()),Dxy_Ss_Sh=avg('Dxy_Ss_Sh'),Dxy_So_Sh=avg('Dxy_So_Sh'),Delta=avg('Delta'),Windows=len(rows),Nonempty=sum(v),Negative=sum(a<0),Positive=sum(a>0),Zero=sum(a==0),Median_window=np.nanmedian(a),P05=np.nanquantile(a,.05),P95=np.nanquantile(a,.95)))
write('Dxy.overall.tsv',stat)
print(stat)
def robustness(k):
    i=same&(count>=k)&(strong>=k)
    neg=i&(delta<0)
    return dict(MinEventsBoth=k,Comparable=i.sum(),SameSign=(np.sign(delta[i])==np.sign(z[i])).sum(),Negative=neg.sum(),NegBoth=(neg&(z<0)).sum(),PosBoth=(i&(delta>0)&(z>0)).sum(),Pearson=pair(delta[i],z[i]))
sens=[robustness(k) for k in [1,10,50,100,200]]
print(sens)
write('Dxy.sensitivity.tsv',sens)
# Continuous profiles and descriptive sorting, no significance claims.
neg=[r for r in rows if r['Delta']!='NA' and float(r['Delta'])<0]
if neg:write('Dxy.negative.tsv',sorted(neg,key=lambda item:float(item['Delta'])))
fig=plt.figure(figsize=(13,8.8))
gs=fig.add_gridspec(3,2,left=.08,right=.97,hspace=.57,wspace=.22,bottom=.14,top=.835,height_ratios=[1,1,1.05])
ax=fig.add_subplot(gs[0,:]);bx=fig.add_subplot(gs[1,:],sharex=ax);cx=fig.add_subplot(gs[2,0]);dx=fig.add_subplot(gs[2,1])
fig.text(.05,.958,'Chr08    /    Relative Dxy to Sh',weight='bold',size=18)
fig.text(.05,.91,'Non-overlapping 50 kb windows    •    Δ = Dxy(Ss, Sh) − Dxy(So, Sh)    •    Equal weight per called sample',size=11)
for flag,col,nm in [('Dxy_Ss_Sh',C['Ss'],'Ss / Sh'),('Dxy_So_Sh',C['So'],'So / Sh')]:
    ax.plot(xx,num(rows,flag),c=col,lw=.9,label=nm)
ax.set_ylabel('Dxy per event')
ax.set_title('A    Pairwise differences',loc='left',size=12,pad=8)
ax.legend(ncol=2,loc='lower right',bbox_to_anchor=(1,1),frameon=False)
ax.set_xlim(0,62.76)
bx.axhline(0,color='#42576C',lw=.75)
for flag,col,name in [(delta<0,C['Ss'],'Closer to Ss'),(delta>=0,C['So'],'Closer to So')]:
    bx.scatter(xx[flag],delta[flag],color=col,s=6,label=name,linewidth=0)
bx.set_ylabel('Δ Dxy');bx.set_xlabel('Chr08 position (Mb)')
bx.legend(loc='lower right',bbox_to_anchor=(1,1),ncol=2,frameon=False)
bx.set_title('B    Direction of the difference',loc='left',size=12,pad=8)
cx.plot(xx,count,c='#365A80',lw=.75,label='All')
cx.plot(xx,strong,c='#968246',lw=.8,label='≥80%')
cx.set(xlabel='Position (Mb)',ylabel='Events',xlim=(0,62.76))
cx.set_title('C    Window support',loc='left',size=12,pad=8)
cx.legend(ncol=2,loc='lower right',bbox_to_anchor=(1,1),frameon=False,fontsize=9)
lim=[min(np.nanmin(z),np.nanmin(delta))-.01,max(np.nanmax(z),np.nanmax(delta))+.01]
dx.plot(lim,lim,c='#708090',ls='--',lw=.8)
dx.axvline(0,c='#BECAD4',lw=.8);dx.axhline(0,c='#BECAD4',lw=.8)
dx.scatter(delta[same],z[same],s=8,alpha=.63,c=np.where(strong[same]>=100,'#265E88','#BA8B3E'),lw=0)
dx.set(xlabel='Δ on primary markers',ylabel='Δ at ≥80% call rate',xlim=lim,ylim=lim)
dx.set_title('D    Call-rate sensitivity',loc='left',size=12,pad=8)
for axes in [ax,bx,cx,dx]:axes.grid(axis='y',color='#E3EBF0')
fig.text(.055,.04,'Panel D compares windows with data in both sets. Gold dots have fewer than 100 events after the group call-rate filter. Negative Δ indicates relative affinity only.',size=9.5)
save(fig,'09_dxy')
