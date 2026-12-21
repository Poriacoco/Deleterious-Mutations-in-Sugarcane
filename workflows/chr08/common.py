from pathlib import Path
import csv, sys
if len(sys.argv)!=3:
    raise SystemExit('Expected REPORT_DIRECTORY NEW_OR_STAGED_OUTPUT_DIRECTORY')
base=Path(sys.argv[1]).resolve()
run=base/'run'
qc=base/'qc'
stage=Path(sys.argv[2]).resolve()
if stage==base or base in stage.parents:
    raise SystemExit('Keep outputs outside the report directory')
def read(p):
    with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def save(p,header,rows):
    p.parent.mkdir(exist_ok=True,parents=True)
    with p.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header.split() if isinstance(header,str) else header)
        w.writerows(rows)
labels={'Sh':'Cultivar','So':'Officinarum','Ss':'Wild','Srob':'Srob'}
inverse={v:k for k,v in labels.items()}
