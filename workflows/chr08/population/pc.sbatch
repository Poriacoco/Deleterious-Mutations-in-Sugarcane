#!/bin/bash
#SBATCH -J Chr08_pc8
#SBATCH --cpus-per-task=3
#SBATCH --mem=12G
#SBATCH -t 02:00:00
#SBATCH -o logs/pc-%A_%a.log
#SBATCH --array=0-1
set -euo pipefail
B=${MINIFORGE_ROOT:-$HOME/miniforge3}
W=$(realpath ../../workflows/chr08/population)
D="$PWD/data_$1"; test -f "$D/PREPARED"; test -f software/tools.ok
L="$PWD/software/libR"
G=So; if [[ $SLURM_ARRAY_TASK_ID == 1 ]]; then G=Ss; fi
dir="step10_$SLURM_ARRAY_JOB_ID/$G"
mkdir -p "$dir";cd "$dir"
cp "$W"/{pc.R,pc.sbatch} ../../software/pcadapt8.patch .
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=2
/usr/bin/time -v -o time.txt "$B"/envs/saccharum-pop/bin/Rscript --vanilla pc.R "$D" "$G" "$L"
test -f PC_DONE
