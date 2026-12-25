#!/bin/bash
#SBATCH -J Chr08_GenWin
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 01:30:00
#SBATCH -o logs/genwin-%j.log
set -euo pipefail
B=${MINIFORGE_ROOT:-$HOME/miniforge3}
ROOT=$(realpath ../..)
export R_LIBS_USER="$PWD/software/libR" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
D=$(realpath "step07_$1");test -f "$D/XP_DONE"
mkdir "genwin_$SLURM_JOB_ID";cd "genwin_$SLURM_JOB_ID"
cp "$ROOT/Saccharum-pg/6. Population genomics/scripts/genwin.r" .
cp "$ROOT/workflows/chr08/population/genwin.sbatch" .
cp "$D/so-ss.Chr08.xpclr" .
/usr/bin/time -v -o time.txt "$B"/envs/saccharum-pop/bin/Rscript --vanilla genwin.r so-ss.Chr08.xpclr > genwin.log
test -s so-ss.Chr08.xpclr.spline; test -s Rplots.pdf
head -3 so-ss.Chr08.xpclr.spline
wc -l so-ss.Chr08.xpclr.spline
touch GENWIN_DONE
