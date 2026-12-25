"""Check full production LD output and write pruning totals."""
import csv,gzip
from pathlib import Path
groups=['Sh','So','Ss','All']
sizes=[237,49,103,389];starts=[0,237,286,0]
modes=['within100kb','pooled100kb','within200markers','Sh200markers','So200markers','Ss200markers']
def rows(f):
    with (gzip.open(f,'rt') if f.suffix=='.gz' else open(f)) as h:
        yield from csv.DictReader(h,delimiter='\t')
allstats=[]
for p in map(Path,('SNP','ALL')):
    markers=list(rows(p/'counts.tsv'))[-1]
    assert len(list(rows(p/'order.tsv')))==389
    decay=list(rows(p/'decay.tsv'))
    assert len(decay)==156
    for t in decay:
        assert int(t['Valid'])+int(t['LowN'])+int(t['ZeroVar'])==int(t['Drawn'])==min(50000,int(t['Pairs']))
        if int(t['Valid']):assert 0<=float(t['MeanR2'])<=1
    for end in {t['HiInclusive'] for t in decay}:
        assert len({(t['Pairs'],t['Seed']) for t in decay if t['Panel']=='shared' and t['HiInclusive']==end})==1
    for i,mode in enumerate(modes):
        stats=list(rows(p/(mode+'.summary.tsv')))[0];allstats.append(stats)
        assert int(stats['Input'])==int(markers['PruneInput' if i<3 else groups[i-3]])
        assert int(stats['Input'])==sum(int(stats[k]) for k in ('Kept','LD','Overlap'))
        assert int(stats['Kept'])==sum(int(stats[k]) for k in ('SNP','Indel','MNP','Other'))
        count=0;prev=0
        with gzip.open(p/(mode+'.keys.tsv.gz'),'rt') as f:
            for line in f:
                fields=line.rstrip('\n').split('\t')
                assert len(fields)==5 and fields[0]=='Chr08' and int(fields[1])>prev
                prev=int(fields[1]);count+=1
        assert count==int(stats['Kept'])>0
with open('pruning.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=allstats[0].keys(),delimiter='\t',lineterminator='\n')
    w.writeheader();w.writerows(allstats)
print('Verified',len(allstats),'pruning panels.')
