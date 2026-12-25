"""Read only completed LD outputs. No genotype processing or refitting of LD."""
import csv, gzip, collections, itertools, statistics, sys
from pathlib import Path
import os
here=Path.cwd()
root=Path(os.environ["LD_RUN"]).resolve()
assert (root/'SUCCESS').exists()
def read(f):
    with f.open() as stream:
        return list(csv.DictReader(stream,delimiter='\t'))
def write(f,fields,rows):
    with (here/f).open('w') as stream:
        w=csv.writer(stream,delimiter='\t',lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)
ds=['SNP','ALL'];gs=['Sh','So','Ss']
def decay():
    bins=[20,50,100,200,500,1000,5000,10000,50000,100000,1000000,10000000]
    allrows=[]; fixed=[]; frac=[]
    fit=read(root/'decay_fit.tsv')
    for d in ds:
        data=read(root/d/'decay.tsv')
        eq=read(root/d/'balanced49.tsv')
        for panel in ['own','shared','balanced']:
            print(d,panel)
            for g in gs:
                rows=[r for r in data if r['Group']==g and r['Panel']==panel]
                if panel!='balanced':
                    curve=[(float(r['MeanBP']),float(r['IsotonicR2'])) for r in fit if r['Dataset']==d and r['Panel']==panel and r['Group']==g]
                    def cross(t):
                        for (x,y),(x1,y1) in zip(curve,curve[1:]):
                            if y>t>=y1:return round(x+(x1-x)*(y-t)/(y-y1),2)
                        return 'NA'
                    fixed.append([d,panel,g,cross(.2),cross(.1)])
                out=[]
                for b in bins:
                    if panel=='balanced':
                        sub=[t for t in eq if t['Group']==g and int(t['HiInclusive'])==b and int(t['Valid'])>=100]
                        vals=[float(r['MeanR2']) for r in sub]
                        lo=sub[0]['LoExclusive'];v=statistics.mean(vals)
                        extra=['NA','NA','NA','NA',min(vals),max(vals)]
                    else:
                        r=next(r for r in rows if int(r['HiInclusive'])==b)
                        lo=r['LoExclusive'];v=float(r['MeanR2'])
                        extra=[r[k] for k in ['MedianR2','P95','Valid','Pairs']]+['NA','NA']
                    allrows.append([d,panel,g,lo,b,round(v,7),*extra])
                    out.append(round(v,4))
                print(g,out)
    for r in allrows:
        if r[0]=='SNP' and r[1]!='balanced':
            s=next(s for s in allrows if s[0]=='ALL' and s[1:5]==r[1:5])
            frac.append([*r[1:5],int(r[9]),int(s[9]),1-int(r[9])/int(s[9]),s[5]-r[5]])
    write('curve_values.tsv','Dataset Panel Group LoBP HiBP MeanR2 MedianR2 P95 Valid CandidatePairs RepMin RepMax',allrows)
    write('thresholds.tsv','Dataset Panel Group BP_at_0.2 BP_at_0.1',fixed)
    write('composition.tsv','Panel Group LoBP HiBP SNPpairs AllPairs NonSNPpairFraction DeltaMeanR2',frac)
    print('upper bounds',bins)
    print('fixed',fixed)
    for b in [20,100,1000,100000]:
        print('nonSNP proportion',b,[round(r[-2],4) for r in frac if r[3]==b])
    for r in allrows:
        if (r[0]=='ALL' and r[4] in [20,100000] or r[4]==100000 and r[1]=='shared') :print(*r)
def pruning():
    raw=read(root/'pruning.tsv')
    cross=[]
    for d in ds:
        own=set()
        for r in raw:
            if r['Dataset']!=d:continue
            name=r['Mode']
            with gzip.open(root/d/(name+'.keys.tsv.gz'),'rt') as f:
                k={line.rstrip('\n') for line in f}
            n=len(k);assert n==int(r['Kept'])
            if name=='within100kb':own=k
            if d=='SNP':snp[name]=k
            g=snp[name]
            cross.append([d,name,n,n/int(r['Input']),len(k&own),len(k&g),len(g-k),len(k-g)])
            print(d,name,n,round(100*n/int(r['Input']),3),'with_main',len(k&own),'shared_with_snp',len(k&g),'snp_lost',len(g-k),'new',len(k-g))
    write('key_overlap.tsv','Dataset Mode Kept RetainedFraction CommonWithWithin100kb CommonWithSNPmode LostSNPmode NewVsSNPmode',cross)
def audit(d):
    dest=root/d
    tally=collections.Counter()
    masks=collections.Counter()
    nodata=set()
    typ=collections.Counter()
    lengths=[]
    with gzip.open(dest/'within100kb.decisions.tsv.gz','rt') as f:
        assert next(f).startswith('CHROM')
        for line in f:
            z=line.rstrip().split('\t'); pos=int(z[1])
            if z[7]=='LD':
                lengths.append(abs(pos-int(z[9])))
                continue
            assert z[7]=='keep'
            mask=int(z[15]);masks[mask]+=1
            typ[(z[6],bool(mask))]+=1
            if not mask:
                assert z[14]=='0'
                nodata.add(pos)
            elif not int(z[14]):tally['no_prior_with_mask']+=1
            else:tally['prior_with_mask']+=1
    with gzip.open(dest/'pooled100kb.keys.tsv.gz','rt') as f:
        pooled={int(z.split('\t')[1]) for z in f}
    assert len(nodata)==masks[0]
    tally['no_eligible']=len(nodata)
    tally['no_eligible_kept_in_pooled']=len(pooled&nodata)
    tally['eligible_kept_in_pooled']=len(pooled-nodata)
    tally['LD_removed']=len(lengths)
    assert max(lengths)<=100000
    for k in [1000,10000,50000]:
        tally['LD_blocker_gt_'+str(k)]=sum(n>k for n in lengths)
    tally['LD_blocker_median']=statistics.median(lengths)
    with gzip.open(dest/'markers.tsv.gz','rt') as f:
        next(f)
        for line in f:
            z=line.split('\t')
            if int(z[1]) not in nodata or z[9]!='1':continue
            call=[int(z[i])>=n for i,n in zip([10,14,18],[190,40,83])]
            tally['no_eligible_call_pass_'+str(sum(call))]+=1
            freq=[float(z[k]) for k in [11,15,19] if z[k]!='NA']
            if all(call) and max(freq)-min(freq)>=.9:tally['no_eligible_high_contrast_all_pass']+=1
    assert sum(tally['no_eligible_call_pass_'+str(i)] for i in range(4))==len(nodata)
    print(d,tally,masks,typ)
    write(d+'_retention.tsv','Metric Count',list(tally.items())+[['GroupMask_'+str(k),v] for k,v in sorted(masks.items())]+[[k+('_eligible' if el else '_ineligible'),v] for (k,el),v in sorted(typ.items())])
snp={}
if __name__=='__main__':
    if len(sys.argv)==1:decay();pruning()
    else:audit(sys.argv[1])
