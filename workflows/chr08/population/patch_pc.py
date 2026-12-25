"""Make a separate matrix-only pcadapt build. Use -1 for raw missing and -1e30 after scaling."""
from pathlib import Path
import shutil,difflib,subprocess
p=Path('pcadapt8')
a=Path('pcadapt-master')
def git(*args):
    return subprocess.check_output(['git','-C',str(a),*args],text=True).strip()
if git('rev-parse','HEAD') != '0d9f6c6f0059408e9671211892d72870938d1e98' or git('status','--porcelain','--ignored'):
    raise RuntimeError("Expected an unmodified pcadapt 4.4.1 checkout")
shutil.copytree(a,p,ignore=shutil.ignore_patterns('.git'))
edits={
'inst/include/pcadapt/mat-acc.h': [('? 3 : geno','? -1 : geno'),('NumericMatrix(4, p)','NumericMatrix(10, p)'),('i < 3;', 'i < 9;'),('_lookup_scale(3, j)', '_lookup_scale(9, j)'),('return _lookup_scale(geno, j);','if (geno < -1 || geno > 8) stop("Invalid dosage");\n    return _lookup_scale(geno == -1 ? 9 : geno, j);')],
'src/af.cpp':[('== 3) { // Checking a 3 is much faster that checking a NA','== -1) {')],
'src/clumping.cpp':[('3 are coding NAs','-1 codes missing in the matrix path'),('!= 3)','!= -1)'),('== 3)','== -1)')],
'src/nb-na.cpp':[('== 3)','== -1)')],
'src/total-var.cpp':[('!= 3)','!= -1)')],
'src/linear-regression.cpp':[('x[i] != 3','x[i] != -1e30'),('ploidy, 3);','ploidy, -1e30);')],
'R/iram.R':[('  # Get dimensions','  if (!is.matrix(input) || !is.integer(input)) stop("Use an integer matrix with NA only")\n  # Get dimensions')],
}
with open('pcadapt8.patch','w') as out:
    for name,pairs in edits.items():
        b=p/name; old=s=b.read_text()
        for x,y in pairs:
            assert x in s,(name,x)
            s=s.replace(x,y)
        b.write_text(s)
        out.writelines(difflib.unified_diff(old.splitlines(True),s.splitlines(True),fromfile='a/'+name,tofile='b/'+name))
