#!/usr/bin/env bash
#SBATCH --job-name=Chr08_LD
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=12G
#SBATCH --time=03:00:00
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err
#SBATCH --export=ALL
set -euo pipefail
exec /usr/bin/time -v bash workflows/chr08/ld/run.sh
