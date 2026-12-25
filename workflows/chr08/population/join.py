"""Align existing per-event, 10 kb, 50 kb and GenWin results without mixing their denominators."""
import csv,sys,math,gzip
from pathlib import Path
import numpy as np
from pc_qc import read,write
stats=Path(sys.argv[1]);xp=Path(sys.argv[2]);pc=Path(sys.argv[3])
d=read(stats/'step09/Dxy.50000.tsv')
for x in d:
    x['DxyStatus']='missing' if x['Delta']=='NA' else ('no_common80' if x['Delta_common80']=='NA' else ('negative_both' if float(x['Delta'])<0 and float(x['Delta_common80'])<0 else 'positive_both' if float(x['Delta'])>0 and float(x['Delta_common80'])>0 else 'switch'))
for subset,tag in [('ALL',''),('common80','_80')]:
    # The 10 kb starts occur every 2 kb. Select exactly one non-overlapping tiling.
    t=read(stats/f'step06/{subset}.10000.tsv')[::5]
    glob=read(stats/f'step06/{subset}.chr.tsv')[0]
    assert sum(int(v['Events']) for v in t)==int(glob['Events'])
    for j,x in enumerate(d):
        seg=t[j*5:(j+1)*5]
        assert seg[0]['Start']==x['Start'] and seg[-1]['End']==x['End']
        x['PiMarkers'+tag]=sum(int(v['Events']) for v in seg)
    for task,ids in [('Pi',['Sh','So','Ss']),('Fst',['Sh_So','Sh_Ss','So_Ss'])]:
        for mode in ['8','AD']:
            for idx in ids:
                def total(rows,label):
                    return sum(float(v[task+mode+label+'_'+idx]) for v in rows)
                assert abs(total(t,'Num')/total(t,'Den')-float(glob[task+mode+'_'+idx]))<1e-9
                for j,x in enumerate(d):
                    seg=t[j*5:(j+1)*5]
                    b=total(seg,'Den')
                    x[task+mode+'_'+idx+tag]=round(total(seg,'Num')/b,10) if b>0 else 'NA'
a=np.loadtxt(xp/'so-ss.Chr08.xpclr')
mask=np.loadtxt(xp/'grid.audit.tsv',skiprows=1)[:,2]>0
pos=np.loadtxt(xp/'events.snp',usecols=(3,),dtype=int)
def index(pos):return (pos.astype(int)-1)//50000
left=np.searchsorted(pos,np.arange(0,len(d)+1)*50000,side='right')
b=index(a[:,3])
for j,x in enumerate(d):
    ix=(b==j)&~mask
    x.update(XP_anchors=left[j+1]-left[j],XP_valid_grids=ix.sum(),XP_masked_grids=sum(mask[b==j]),
             XP_mean=round(a[ix,5].mean(),8) if ix.any() else 'NA',XP_max=round(a[ix,5].max(),8) if ix.any() else 'NA')
assert sum(x['XP_anchors'] for x in d)==len(pos)
gw=read('XPCLR.GenWin.ranked.tsv')
for i,r in enumerate(gw,1):
    lo=float(r['Start_bp']);hi=float(r['End_bp'])
    local=np.searchsorted(pos,hi,side='right')-np.searchsorted(pos,lo)
    r['Rank']=i;r['Anchors_inside_GenWin']=local
    p=int(r['PeakBP'])
    r['Anchors_in_peak_search']=np.searchsorted(pos,p+250000,side='right')-np.searchsorted(pos,p-250000)
    x=d[(p-1)//50000]
    for k in ['Start','End','PiMarkers','PiMarkers_80','Fst8_So_Ss','Fst8_So_Ss_80','Pi8_So','Pi8_Ss','Events','Delta','Delta_common80']:
        r['Peak50kb_'+k]=x[k]
write('GenWin.context.tsv',gw)
for g in ['So','Ss']:
    cases=read(pc/g/'outliers.tsv')
    per=np.bincount([(int(r['POS'])-1)//50000 for r in cases],minlength=len(d))
    for j,x in enumerate(d):x[g+'_outliers']=per[j]
    scores=read(pc/g/'scores.tsv')
    for col in ['PC1','PC2','PC3']:
        u=np.array([float(r[col]) for r in scores])
        assert np.isclose(u@u,1)
        print(g,col,'largest fraction of squared score',np.max(u*u),scores[np.abs(u).argmax()]['IID'])
write('Chr08.aligned.50kb.tsv',d)
confirmed=[x for x in d if x['DxyStatus']=='negative_both']
write('Dxy.negative_both.tsv',confirmed)
with open('Dxy.negative_both.bed','w') as f:
    for x in confirmed:print(x['Chrom'],x['Start'],x['End'],x['Delta'],x['Delta_common80'],x['Events'],x['Events_common80'],sep='\t',file=f)
print('both negative',len(confirmed),'counts', {k:sum(x['DxyStatus']==k for x in d) for k in ('missing','no_common80','switch','negative_both','positive_both')})
assert len(confirmed)==sum(x['DxyStatus']=='negative_both' for x in d)
print("GenWin top peak region",gw[0])
for p in [14050001,24639798,25561798,37341773,52900001]:
    x=d[(p-1)//50000]
    print(p,[(k,x[k]) for k in ['PiMarkers','PiMarkers_80','Events','Events_common80','Delta','Delta_common80','Fst8_So_Ss','Fst8_So_Ss_80','XP_anchors','So_outliers','Ss_outliers']])
