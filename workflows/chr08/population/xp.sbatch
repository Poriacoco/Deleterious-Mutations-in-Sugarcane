#!/bin/bash
#SBATCH -J Chr08_XPCLR
#SBATCH -c 16
#SBATCH --mem=28G
#SBATCH -t 03:00:00
#SBATCH -o logs/xp-%j.log
set -euo pipefail
B=${MINIFORGE_ROOT:-$HOME/miniforge3}
D="$PWD/data_$1"; test -f "$D/PREPARED"
W=$(realpath ../../workflows/chr08/population)
EXE="$PWD/software/xp_work/XPCLR"
out=step07_$SLURM_JOB_ID; mkdir "$out"; cd "$out"
cp "$W"/{xp_input.py,xp.sbatch,patch_xp.py} ../software/xpclr.patch .
sha256sum "$EXE" xp_input.py xp.sbatch patch_xp.py xpclr.patch > versions.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY="$B"/bin/python3
"$PY" xp_input.py "$D"
unset XP_LIMIT
export XP_PARTS=$SLURM_CPUS_PER_TASK
jobs=""
for ((j=0;j<XP_PARTS;j++)); do
  XP_RANK=$j /usr/bin/time -v -o "part$j.time" "$EXE" -xpclr so.geno ss.geno events.snp "p$j" -w1 0.005 100 1000 8 -p0 0.7 > "part$j.out" 2> "part$j.err" &
  jobs="$jobs $!"
done
failed=0
for job in $jobs; do wait "$job" || failed=1; done
test "$failed" = 0
LC_ALL=C sort -k2,2n p[0-9]*.xpclr.txt > so-ss.Chr08.xpclr
"$PY" - <<'PY'
import numpy as np
m=np.loadtxt('events.snp',usecols=[3],dtype='int64')
a=np.loadtxt("so-ss.Chr08.xpclr")
n=(m[-1]-m[0])//1000
assert a.shape==(n,7)
assert np.all(a[:,0]==8) and np.array_equal(a[:,1],np.arange(n)) and np.array_equal(a[:,3],m[0]+np.arange(n)*1000)
assert np.allclose(a[:,4],a[:,3]*1e-8,atol=1e-10,rtol=0)
assert np.all((a[:,2]>=0)&(a[:,2]<=100))
i=len(m)-2-np.argmax(np.diff(m)[::-1])
gap=(a[:,3]>=m[i])&(a[:,3]<=m[i+1])
valid=(a[:,2]>0)&np.isfinite(a[:,5])
assert valid.sum()>.9*n and np.all(a[gap & valid,5]==0)
print('markers, grids, valid, maxgap_start, maxgap_end, masked_by_XPCLR',len(m),n,valid.sum(),m[i],m[i+1],gap.sum())
np.savetxt('grid.audit.tsv',np.c_[a[:,3],valid,gap],delimiter='\t',header='Position\tFiniteNonempty\tXPCLR_maxgap',comments='',fmt='%d')
PY
touch XP_DONE
