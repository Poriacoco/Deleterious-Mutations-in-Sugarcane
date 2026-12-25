#!/bin/bash
#SBATCH -J Chr08_piDxy
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 00:40:00
#SBATCH -o logs/windows-%j.log
set -euo pipefail
B=${MINIFORGE_ROOT:-$HOME/miniforge3}
D="$PWD/data_$1";P="$PWD/pia_$2"
test -f "$D/PREPARED"; test -f "$P/PIA_DONE"
W=$(realpath ../../workflows/chr08/population)
mkdir "stats_$SLURM_JOB_ID";cd "stats_$SLURM_JOB_ID"
cp "$W"/{windows.py,windows.sbatch} .
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/usr/bin/time -v -o time.txt "$B"/bin/python3 -u windows.py "$D" "$P"
test "$(wc -l < step09/Dxy.50000.tsv)" = 1257
touch WINDOWS_DONE
