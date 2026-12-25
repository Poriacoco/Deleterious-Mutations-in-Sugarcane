"""Diagnostic summaries of pcadapt and joined variant identities. No new model fit."""
import csv,sys,gzip,collections,math
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'figure.facecolor':'white','text.color':'#152f44','axes.labelcolor':'#253f53','axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':'#cbd7df','axes.titleweight':'bold','axes.titlecolor':'#152f44','axes.axisbelow':True,'xtick.color':'#415e72','ytick.color':'#415e72','xtick.major.size':3,'ytick.major.size':0,'pdf.fonttype':42})
color={'Sh':'#245C9E','So':'#C96210','Ss':'#078474'}
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
    with open(p,'w') as f:
        w=csv.DictWriter(f,rows[0].keys(),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def corr(a,b):return np.corrcoef(a,b)[0,1]
def save(fig,n):
    for ext in ['png','pdf']:fig.savefig(n+'.'+ext,dpi=180,bbox_inches='tight',pad_inches=.2)
    plt.close(fig)
if __name__=='__main__':
    D=Path(sys.argv[1]);P=Path(sys.argv[2]);ref=Path(sys.argv[3])
    depth={r['IID']:r for r in read(ref)}
    qc=[];clusters=[];req={};peaks=[];samples=[]
    fig,axes=plt.subplots(3,2,figsize=(13.6,10.2),gridspec_kw={'height_ratios':[1.5,.96,.96]})
    fig.subplots_adjust(hspace=.55,wspace=.22,left=.065,right=.97,bottom=.12,top=.865)
    fig.text(.055,.957,'Chr08     /     pcadapt within So and Ss',weight='bold',size=18)
    fig.text(.055,.916,'All biallelic events    •    K = 3 scan    •    Bonferroni family-wise threshold 0.10 per population',size=11)
    for j,g in enumerate(['So','Ss']):
        path=P/g
        sample=read(path/'scores.tsv')
        assert [t['IID'] for t in sample]==(D/(g+'.line')).read_text().splitlines()
        summ=read(path/'summary.tsv')[0]
        s=read(path/'scree.tsv')
        n=len(sample)
        for t in sample:
            r=depth[t['IID']];assert g==r['Group']
            samples.append({**t,'MissingRate':1-float(t['CallRate']),'MeanDP_PCoA':r['MeanDP']})
        for pc in ['PC1','PC2','PC3']:
            vals=[float(t[pc]) for t in sample]
            miss=[1-float(t['CallRate']) for t in sample];dp=[float(depth[t['IID']]['MeanDP']) for t in sample]
            qc.append({'Group':g,'PC':pc,'N':n,'r_Missing':corr(vals,miss),'r_MeanDP_PCoA':corr(vals,dp),'MaxAbsID':sample[np.argmax(np.abs(vals))]['IID'],'MaxAbsScore':max(map(abs,vals))})
        a=axes[0,j];b=axes[1,j];c=axes[2,j]
        count=int(summ['Filtered'])
        pos=np.zeros(count,int);pv=np.full(count,np.nan);load=np.zeros((count,3));idx=np.zeros(count,int);nn=np.zeros(count,int)
        with gzip.open(path/'markers.tsv.gz','rt') as stream:
            z=csv.reader(stream,delimiter='\t');hdr=next(z)
            assert hdr[8:12]==['PC1','PC2','PC3','P']
            for k,row in enumerate(z):
                pos[k]=int(row[1]);idx[k]=int(row[0]);nn[k]=int(row[3])
                if row[11]!='NA':
                    pv[k]=float(row[11]);load[k,:]=list(map(float,row[8:11]))
                    assert 0<=pv[k]<=1
                    assert (row[15]=='TRUE')==(pv[k]*count<.1)
        assert k+1==count and (np.diff(pos)>=0).all()
        out=(pv*count<.1)
        assert out.sum()==int(summ['Outliers'])
        assert set(idx[out])==set(int(r['Row']) for r in read(path/'outliers.tsv'))
        for k in np.flatnonzero(out):
            req.setdefault(idx[k],[]).append({'Group':g,'Row':idx[k],'POS':pos[k],'N':nn[k],'CallRate':nn[k]/n,'P':pv[k],'Bonferroni':pv[k]*count,'LargestAbsLoading':'PC'+str(np.abs(load[k]).argmax()+1)})
        mb=(pos-1)//1000000
        for region in range(63):
            ok=(mb==region)&np.isfinite(pv)
            clusters.append({'Group':g,'Start':region*1000000,'End':min(62755067,(region+1)*1000000),'N_tested':ok.sum(),'N_outlier':(ok&out).sum(),'Fraction_outlier':(ok&out).sum()/max(1,ok.sum()),'PC1_loading2':np.sum(load[ok,0]**2),'PC2_loading2':np.sum(load[ok,1]**2),'PC3_loading2':np.sum(load[ok,2]**2)})
        print(g,'outliers',out.sum(),'outlier call, all call',np.mean(nn[out]/n),np.mean(nn/n),'top bins',collections.Counter(mb[out]).most_common(5),'largest loading',collections.Counter(np.argmax(abs(load[out]),axis=1)+1))
        y=-np.log10(np.maximum(pv,1e-310))
        # Thin only the visual background: maximum P evidence within each 1 kb bin, plus all outliers.
        cand=np.flatnonzero(np.isfinite(y)&~out);group=(pos[cand]-1)//1000
        ii=cand[np.lexsort((-y[cand],group))]
        sub=ii[np.r_[True,np.diff((pos[ii]-1)//1000)>0]]
        a.scatter(pos[sub]/1e6,y[sub],s=2,c=np.where((mb[sub]//5)%2,'#799bb6','#bdd2e2'),lw=0,rasterized=True)
        a.scatter(pos[out]/1e6,y[out],s=10,c=color[g],lw=0,rasterized=True)
        a.axhline(-math.log10(.1/count),ls='--',color='#8D4341',lw=1)
        a.set(xlim=(0,62.76),ylim=(0,np.nanmax(y)*1.13),ylabel='−log₁₀ P',xlabel='Chr08 position (Mb)')
        a.set_title(f"{g}    /    {n} samples     ·     {out.sum():,} outliers",loc='left',pad=10)
        a.grid(axis='y',color='#e7edf2')
        b.plot(np.arange(1,21),[100*float(v['VarianceFraction']) for v in s],c=color[g],lw=2,marker='o',ms=4)
        b.axvline(3,color='#8498A4',ls=':',lw=1.2)
        b.set(xticks=[1,3,5,10,15,20],xlim=(.75,20.25),xlabel='Principal component',ylabel='Variance (%)')
        b.set_title('K = 20    /    LD-clumped markers',loc='left',fontsize=11)
        b.grid(axis='y',color='#e7edf2')
        c.hist(pv[np.isfinite(pv)],bins=np.linspace(0,1,51),color=color[g],rwidth=.92)
        c.set(xlim=(0,1),xlabel='P value',ylabel='Events')
        c.set_title('K = 3    /    P-value distribution',loc='left',fontsize=11)
        c.grid(axis='y',color='#e7edf2')
    with gzip.open(D/'events.keys.tsv.gz','rt') as f:
        h=next(f)
        for i,line in enumerate(f,1):
            if i in req:
                chrom,pos,id0,ref,alt,t,r=line.rstrip().split('\t')
                for item in req[i]:
                    assert int(pos)==item['POS'] and int(r)==item['Row']
                    peaks.append({**item,'Chrom':chrom,'ID':id0,'REF':ref,'ALT':alt,'Type':t})
    assert len(peaks)==sum(map(len,req.values()))
    write('pcadapt.outliers.annotated.tsv',sorted(peaks,key=lambda v:(v['Group'],v['P'])))
    write('pcadapt.samples.tsv',samples)
    write('pcadapt.QC.tsv',qc);write('pcadapt.1Mb.tsv',clusters)
    print('shared outliers',sum(len(v)==2 for v in req.values()))
    fig.text(.055,.045,'Dots show every outlier and the strongest remaining signal per 1 kb. Dashed line shows the Bonferroni threshold.',size=10)
    fig.text(.055,.02,'K = 20 uses clumping (200 markers, r² > 0.1). K = 3 uses all variable markers passing the original filters. Y scales differ by group.',size=10)
    save(fig,'10_pcadapt')
