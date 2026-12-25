#!/bin/bash
#SBATCH -J chr08_tools
#SBATCH -c 3
#SBATCH --mem=10G
#SBATCH -t 00:45:00
#SBATCH -o logs/env-%j.log
set -euo pipefail
B=${MINIFORGE_ROOT:-$HOME/miniforge3}
cd software
W="$PWD/../../../workflows/chr08/population"
P="$B/envs/saccharum-pop"
test -x "$P/bin/Rscript"
source "$B/etc/profile.d/conda.sh"
conda activate "$P"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MAKEFLAGS=-j3
mkdir -p libR
echo 'b2a7c7ba4701771f5c37834f3c312504f8df7845ff486eba09b3f78088e6c53b  GenWin_1.0.tar.gz' | sha256sum -c -
echo '091f597f411c296be3527ad8fcfe98711e839bd57d2dbfb5faaca97635004db0  XPCLR.tar' | sha256sum -c -
tar -xf XPCLR.tar
"$B/bin/python3" "$W/patch_pc.py"
"$B/bin/python3" "$W/patch_xp.py"
( cd xp_work && x86_64-conda-linux-gnu-g++ -O3 -std=gnu++11 -fpermissive xpclr.cpp HUALIB/hualib.cpp HUALIB/p2sweep.cpp -lm -o XPCLR )

R CMD INSTALL -l "$PWD/libR" GenWin_1.0.tar.gz
R CMD INSTALL --preclean -l "$PWD/libR" pcadapt8
Rscript --vanilla -e '.libPaths(c("libR",.libPaths())); library(GenWin);library(pcadapt);sessionInfo()'
piawka list
touch tools.ok
