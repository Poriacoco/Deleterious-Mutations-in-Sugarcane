"""Patch XP-CLR 1.0 locally. Keep the original likelihood, grid, population-wide w and RNG."""
from pathlib import Path
import hashlib,difflib,shutil
assert hashlib.sha256(Path('XPCLR.tar').read_bytes()).hexdigest()=='091f597f411c296be3527ad8fcfe98711e839bd57d2dbfb5faaca97635004db0'
src=Path('XPCLR/src')
dst=Path('xp_work')
shutil.copytree(src,dst,dirs_exist_ok=True)
changes=[]
def save(name,s):
    old=(src/name).read_text()
    changes.extend(difflib.unified_diff(old.splitlines(True),s.splitlines(True),fromfile='a/'+name,tofile='b/'+name))
    (dst/name).write_text(s)
s=(src/'xpclr.cpp').read_text()
for a,b in [
('#include "xpclr.h"','#include <cstring>\n#include <cstdlib>\n#include "xpclr.h"'),
('MAXSNPLENGTH 400000','MAXSNPLENGTH 1860000'),('MAXHAP 3000','MAXHAP 210'),('MAXSNPINWINDOW 10000','MAXSNPINWINDOW 1860000'),
('hapN1=count2;', 'hapN1=count2+1; if(hapN1!=98) return 3;'),
('hapN2=count2;', 'hapN2=count2+1; if(hapN2!=206 || snpN!=count1) return 4;'),
('centroPosition=determineCentromere(pposition,snpN);','''centroPosition=determineCentromere(pposition,snpN);
    fprintf(stderr,"retained=%d max_gap_bp=%.0f..%.0f\\n",snpN,pposition[centroPosition-1],pposition[centroPosition]);
    int parts=getenv("XP_PARTS")?atoi(getenv("XP_PARTS")):1;
    int rank=getenv("XP_RANK")?atoi(getenv("XP_RANK")):0;
    if (rank<0 || rank>=parts) return 5;'''),
('for(i=tempI;i<gridNumber;i++)','''if(getenv("XP_LIMIT")) gridNumber=MIN(gridNumber,atoi(getenv("XP_LIMIT")));
        for(i=tempI;i<gridNumber;i++)'''),
('printf("\\rprocess:', 'if(i%1000==0) printf("\\rprocess:'),
('getWeight(data2,hapN2,indexHC,snpList,snpListLength,wt,ccorr,phaseIndicator);','''if(i%parts!=rank) continue; // every worker advances the serial random stream before this check
               if(!snpListLength) {
                   fprintf(fOut1,"%d %d 0 %.0f %.10f nan nan\\n",cchrn,i,phGridPosition[i],gridPosition[i]);
                   continue;
               }
               getWeight(data2,hapN2,indexHC,snpList,snpListLength,wt,ccorr,phaseIndicator);'''),
('"%d %d %d %f %f %f %f\\n",cchrn,i,snpListLength', '"%d %d %d %.0f %.10f %.12g %.10g\\n",cchrn,i,snpListLength')]:
    assert a in s,a
    s=s.replace(a,b)
save('xpclr.cpp',s)
s=(src/'HUALIB/p2sweep.cpp').read_text()
l=s.index('int getSnpWindow(double')
r=s.index('/*\nint getSnpWindowPPGW',l)
s=s[:l]+'''int getSnpWindow(double* pos,int snpN,int* snpList,int* n,int cap,double center,double width) {
  int lo=0,hi=snpN;
  while(lo<hi){int mid=(lo+hi)/2;if(pos[mid]<center-width/2-1e-13)lo=mid+1;else hi=mid;}
  *n=0;
  for(int k=lo;k<snpN && pos[k]<=center+width/2+1e-13;k++)snpList[(*n)++]=k;
  return *n>cap;
}

'''+s[r:]
l=s.index('int getSubsetSnpWindow(int')
r=s.index('int getSubsetSnpWindow_ms',l)
s=s[:l]+s[l:r].replace('snpList[snpNN];','snpList[snpNN-1];').replace('*snpListLength=snpNN;','*snpListLength=snpNN; return 0;')+s[r:]
l=s.index('for(k=0;k<hapN;k++)',s.index('vec2=ivector(0,hapN);',s.index('int getWeight(int **data2')))
r=s.index('corr=fabs',l)
s=s[:l]+'''if (j==i) { tempValue+=1; continue; }
              int good=0, na=0, nb=0;
              for(k=0;k<hapN;k+=2) {
                 int a=data2[k][indexx[snpList[i]]],b=data2[k][indexx[snpList[j]]];
                 if(a==9 || b==9)continue;
                 vec1[good]=a;vec2[good]=b;
                 vec1[good+1]=data2[k+1][indexx[snpList[i]]];
                 vec2[good+1]=data2[k+1][indexx[snpList[j]]];
                 na+=vec1[good]+vec1[good+1];nb+=vec2[good]+vec2[good+1];
                 good+=2;
              }
              if (!na || na==good || !nb || nb==good) continue;
              phase2loci_em(vec1,vec2,good,&pAB,&pA,&pB);
              '''+s[r:]
assert 'theta=-999999.0;' in s
s=s.replace('theta=-999999.0;', 'theta=0.5;')
save('HUALIB/p2sweep.cpp',s)
Path('xpclr.patch').write_text(''.join(changes))
